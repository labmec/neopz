#include "cgcomputecondition.h"
#include "cg.h"
#include "TPZMatrixSolver.h"
#include "pzfmatrix.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>

namespace {
template<class T>
constexpr T Precision() {
    return std::is_same_v<T, float> ? T(2.e-4) : T(2.e-11);
}

template<class T>
void RequireRelative(T actual, T expected, T tolerance = Precision<T>()) {
    REQUIRE(std::isfinite(actual));
    REQUIRE(std::abs(actual-expected) <= tolerance*std::abs(expected));
}

template<class T>
class CountingMatrix : public TPZFMatrix<T> {
public:
    explicit CountingMatrix(int size) : TPZFMatrix<T>(size,size,T(0)) {}
    mutable int products = 0;
    void MultAdd(const TPZFMatrix<T> &x, const TPZFMatrix<T> &y, TPZFMatrix<T> &z,
                 T alpha = T(1), T beta = T(0), int opt = 0) const override {
        ++products;
        TPZFMatrix<T>::MultAdd(x,y,z,alpha,beta,opt);
    }
};

template<class T>
class DiagonalPreconditioner : public TPZMatrixSolver<T> {
public:
    explicit DiagonalPreconditioner(std::vector<T> diagonal) : values(std::move(diagonal)) {}
    int applications = 0;
    void Solve(const TPZFMatrix<T> &rhs, TPZFMatrix<T> &result,
               TPZFMatrix<T> * = nullptr) override {
        ++applications;
        result.Redim(rhs.Rows(),rhs.Cols());
        for (int64_t j = 0; j < rhs.Cols(); ++j)
            for (int64_t i = 0; i < rhs.Rows(); ++i) result(i,j) = rhs(i,j)/values[i];
    }
    TPZSolver *Clone() const override { return new DiagonalPreconditioner(*this); }
private:
    std::vector<T> values;
};

template<class T>
void SetDiagonal(CountingMatrix<T> &matrix, const std::vector<T> &values) {
    matrix.Zero();
    for (int i = 0; i < static_cast<int>(values.size()); ++i) matrix(i,i) = values[i];
}

template<class T>
T TrueRelativeResidual(const TPZFMatrix<T> &matrix, const TPZFMatrix<T> &x,
                       const TPZFMatrix<T> &rhs) {
    T residual = 0., norm = 0.;
    for (int64_t i = 0; i < matrix.Rows(); ++i) {
        T value = rhs(i,0);
        for (int64_t j = 0; j < matrix.Cols(); ++j) value -= matrix(i,j)*x(j,0);
        residual += value*value;
        norm += rhs(i,0)*rhs(i,0);
    }
    return std::sqrt(residual/(norm == T(0) ? T(1) : norm));
}

template<class T>
T SolveTolerance() { return std::is_same_v<T,float> ? T(1.e-5) : T(1.e-12); }
}

TEMPLATE_TEST_CASE("CG condition estimates recover a known rotated SPD spectrum",
                   "[cg][condition]", float, double, long double) {
    using T = TestType;
    CountingMatrix<T> matrix(3);
    const T a = T(1)/std::sqrt(T(2)), b = T(1)/std::sqrt(T(6)), c = T(1)/std::sqrt(T(3));
    const T q[3][3] = {{a,-b,c},{a,b,-c},{T(0),T(2)*b,c}};
    const T eigenvalues[3] = {T(1),T(4),T(9)};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) matrix(i,j) += q[i][k]*eigenvalues[k]*q[j][k];
    TPZFMatrix<T> rhs(3,1,T(1)), x(3,1,T(0)), residual;
    DiagonalPreconditioner<T> preconditioner({T(1),T(1),T(1)});
    TPZCGConditionEstimate<T> estimate;
    int64_t iterations = 12;
    T tolerance = SolveTolerance<T>();
    REQUIRE(CGComputeCondition<T>(matrix,x,rhs,preconditioner,&residual,
                                   iterations,tolerance,0,estimate) == 0);
    REQUIRE(estimate.status == TPZCGStatus::Converged);
    REQUIRE(estimate.iterations == iterations);
    REQUIRE(estimate.valid);
    REQUIRE(estimate.diagonal.size() == static_cast<size_t>(iterations));
    REQUIRE(estimate.offDiagonal.size()+1 == estimate.diagonal.size());
    RequireRelative(estimate.lambdaMin,T(1));
    RequireRelative(estimate.lambdaMax,T(9));
    RequireRelative(estimate.conditionNumber,T(9));
    REQUIRE(TrueRelativeResidual<T>(matrix,x,rhs) <= Precision<T>());
    REQUIRE(matrix.products == iterations);
    REQUIRE(preconditioner.applications == iterations);
}

TEMPLATE_TEST_CASE("CG condition estimate describes the preconditioned spectrum",
                   "[cg][condition]", float, double) {
    using T = TestType;
    CountingMatrix<T> matrix(3);
    SetDiagonal<T>(matrix,{T(1),T(4),T(9)});
    TPZFMatrix<T> rhs(3,1,T(1)), x(3,1,T(0)), residual;
    DiagonalPreconditioner<T> preconditioner({T(1),T(2),T(3)});
    TPZCGConditionEstimate<T> estimate;
    int64_t iterations = 12;
    T tolerance = SolveTolerance<T>();
    REQUIRE(CGComputeCondition<T>(matrix,x,rhs,preconditioner,&residual,
                                   iterations,tolerance,0,estimate) == 0);
    REQUIRE(estimate.valid);
    RequireRelative(estimate.lambdaMin,T(1));
    RequireRelative(estimate.lambdaMax,T(3));
    RequireRelative(estimate.conditionNumber,T(3));
    REQUIRE(matrix.products == iterations);
    REQUIRE(preconditioner.applications == iterations);

    // Match the established PCG path, including its arithmetic and work counts.
    const int newProducts = matrix.products;
    matrix.products = 0;
    TPZFMatrix<T> reference(3,1,T(0)), referenceResidual;
    DiagonalPreconditioner<T> referencePreconditioner({T(1),T(2),T(3)});
    int64_t referenceIterations = 12;
    T referenceTolerance = SolveTolerance<T>();
    REQUIRE(CG<T>(matrix,reference,rhs,referencePreconditioner,&referenceResidual,
                   referenceIterations,referenceTolerance,0) == 0);
    REQUIRE(referenceIterations == iterations);
    REQUIRE(matrix.products == newProducts);
    REQUIRE(referencePreconditioner.applications == preconditioner.applications);
    for (int i = 0; i < 3; ++i) {
        RequireRelative(x(i,0),reference(i,0));
        REQUIRE(std::abs(residual(i,0)-referenceResidual(i,0)) <= Precision<T>());
    }
    REQUIRE(TrueRelativeResidual<T>(matrix,x,rhs) <= Precision<T>());
}

TEST_CASE("CG estimates a noncommuting SPD-preconditioned operator from a current guess",
          "[cg][condition]") {
    CountingMatrix<double> matrix(3);
    const double a = 1./std::sqrt(2.), b = 1./std::sqrt(6.), c = 1./std::sqrt(3.);
    const double q[3][3] = {{a,-b,c},{a,b,-c},{0.,2.*b,c}};
    const double eigenvalues[3] = {1.,4.,9.}, scaling[3] = {1.,2.,3.};
    // A = D Q Lambda Q^T D, M = D^2: the symmetric preconditioned
    // operator is Q Lambda Q^T, although A and M do not commute.
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k)
                matrix(i,j) += scaling[i]*q[i][k]*eigenvalues[k]*q[j][k]*scaling[j];
    TPZFMatrix<double> rhs(3,1,1.), x(3,1,.25), residual;
    DiagonalPreconditioner<double> preconditioner({1.,4.,9.});
    TPZCGConditionEstimate<double> estimate;
    int64_t iterations = 12;
    double tolerance = 1.e-12;
    REQUIRE(CGComputeCondition<double>(matrix,x,rhs,preconditioner,&residual,
                                        iterations,tolerance,1,estimate) == 0);
    REQUIRE(estimate.status == TPZCGStatus::Converged);
    REQUIRE(estimate.valid);
    RequireRelative(estimate.lambdaMin,1.);
    RequireRelative(estimate.lambdaMax,9.);
    RequireRelative(estimate.conditionNumber,9.);
    REQUIRE(TrueRelativeResidual<double>(matrix,x,rhs) < 1.e-11);
    REQUIRE(matrix.products == iterations+1);
    REQUIRE(preconditioner.applications == iterations);
}

TEST_CASE("CG Ritz estimates reflect only the excited Krylov spectrum", "[cg][condition]") {
    CountingMatrix<double> matrix(3);
    SetDiagonal<double>(matrix,{1.,4.,9.});
    TPZFMatrix<double> rhs(3,1,0.), x(3,1,0.);
    rhs(1,0) = 2.;
    DiagonalPreconditioner<double> preconditioner({1.,1.,1.});
    TPZCGConditionEstimate<double> estimate;
    int64_t iterations = 10;
    double tolerance = 1.e-12;
    REQUIRE(CGComputeCondition<double>(matrix,x,rhs,preconditioner,nullptr,
                                        iterations,tolerance,0,estimate) == 0);
    REQUIRE(iterations == 1);
    REQUIRE(estimate.valid);
    RequireRelative(estimate.lambdaMin,4.);
    RequireRelative(estimate.lambdaMax,4.);
    RequireRelative(estimate.conditionNumber,1.);
    REQUIRE(matrix.products == 1);
    REQUIRE(preconditioner.applications == 1);
}

TEST_CASE("CG condition diagnostics handle initial convergence and report reuse", "[cg][condition]") {
    CountingMatrix<double> matrix(2);
    SetDiagonal<double>(matrix,{2.,4.});
    TPZFMatrix<double> rhs(2,1,0.), x(2,1,1.), residual;
    rhs(0,0) = 2.; rhs(1,0) = 4.;
    DiagonalPreconditioner<double> preconditioner({1.,1.});
    TPZCGConditionEstimate<double> estimate;
    REQUIRE(estimate.Append(.5,0.));
    REQUIRE(estimate.ComputeEigenvalueEstimates());
    REQUIRE(estimate.valid);
    int64_t iterations = 10;
    double tolerance = 1.e-12;
    REQUIRE(CGComputeCondition<double>(matrix,x,rhs,preconditioner,&residual,
                                        iterations,tolerance,1,estimate) == 0);
    REQUIRE(iterations == 0);
    REQUIRE(estimate.iterations == 0);
    REQUIRE(estimate.status == TPZCGStatus::Converged);
    REQUIRE_FALSE(estimate.valid);
    REQUIRE(estimate.diagonal.empty());
    REQUIRE(estimate.offDiagonal.empty());
    REQUIRE(std::isnan(estimate.conditionNumber));
    REQUIRE(matrix.products == 1);
    REQUIRE(preconditioner.applications == 0);
    REQUIRE(Norm(residual) == 0.);

    rhs.Zero(); x.Zero(); matrix.products = 0;
    iterations = 10; tolerance = 1.e-12;
    REQUIRE(CGComputeCondition<double>(matrix,x,rhs,preconditioner,nullptr,
                                        iterations,tolerance,0,estimate) == 0);
    REQUIRE(iterations == 0);
    REQUIRE_FALSE(estimate.valid);
    REQUIRE(matrix.products == 0);
    REQUIRE(preconditioner.applications == 0);
}

TEST_CASE("CG estimates remain available when the iteration budget is exhausted", "[cg][condition]") {
    const int64_t budget = GENERATE(int64_t(0),int64_t(1));
    CountingMatrix<double> matrix(3);
    SetDiagonal<double>(matrix,{1.,4.,9.});
    TPZFMatrix<double> rhs(3,1,1.), x(3,1,0.);
    DiagonalPreconditioner<double> preconditioner({1.,1.,1.});
    TPZCGConditionEstimate<double> estimate;
    int64_t iterations = budget;
    double tolerance = 1.e-14;
    REQUIRE(CGComputeCondition<double>(matrix,x,rhs,preconditioner,nullptr,
                                        iterations,tolerance,0,estimate) == 1);
    REQUIRE(estimate.status == TPZCGStatus::IterationLimit);
    REQUIRE(iterations == budget);
    REQUIRE(estimate.iterations == budget);
    REQUIRE(matrix.products == budget);
    REQUIRE(preconditioner.applications == budget);
    REQUIRE(estimate.valid == (budget != 0));
    if (budget) RequireRelative(estimate.conditionNumber,1.);
}

TEST_CASE("CG diagnoses loss of positive definiteness before dividing", "[cg][condition]") {
    const int scenario = GENERATE(0,1,2);
    CountingMatrix<double> matrix(2);
    SetDiagonal<double>(matrix,scenario == 0 ? std::vector<double>{-1.,-2.} :
                               scenario == 1 ? std::vector<double>{0.,0.} :
                                               std::vector<double>{1.,2.});
    DiagonalPreconditioner<double> preconditioner(scenario == 2 ? std::vector<double>{-1.,-1.} :
                                                                   std::vector<double>{1.,1.});
    TPZFMatrix<double> rhs(2,1,1.), x(2,1,0.);
    TPZCGConditionEstimate<double> estimate;
    int64_t iterations = 10;
    double tolerance = 1.e-12;
    REQUIRE(CGComputeCondition<double>(matrix,x,rhs,preconditioner,nullptr,
                                        iterations,tolerance,0,estimate) == 2);
    REQUIRE(estimate.status == (scenario == 2 ? TPZCGStatus::NonPositivePreconditioner :
                                               TPZCGStatus::NonPositiveCurvature));
    REQUIRE(iterations == 0);
    REQUIRE(estimate.iterations == 0);
    REQUIRE_FALSE(estimate.valid);
    REQUIRE(std::isfinite(tolerance));
    REQUIRE(std::isfinite(Norm(x)));
}

TEST_CASE("CG rejects invalid shapes and solver settings", "[cg][condition]") {
    const int scenario = GENERATE(0,1,2,3,4,5);
    CountingMatrix<double> matrix(2);
    SetDiagonal<double>(matrix,{1.,2.});
    TPZFMatrix<double> rhs(scenario == 0 ? 3 : 2,scenario == 1 ? 2 : 1,1.), x(2,1,0.);
    DiagonalPreconditioner<double> preconditioner({1.,1.});
    TPZCGConditionEstimate<double> estimate;
    int64_t iterations = scenario == 2 ? -1 : 10;
    double tolerance = scenario == 3 ? -1. : 1.e-12;
    if (scenario == 4) rhs(0,0) = std::numeric_limits<double>::infinity();
    if (scenario == 5) tolerance = std::numeric_limits<double>::quiet_NaN();
    REQUIRE(CGComputeCondition<double>(matrix,x,rhs,preconditioner,nullptr,
                                        iterations,tolerance,0,estimate) == 3);
    REQUIRE(estimate.status == TPZCGStatus::InvalidInput);
    REQUIRE_FALSE(estimate.valid);
    REQUIRE(matrix.products == 0);
    REQUIRE(preconditioner.applications == 0);
}

TEST_CASE("CG rejects nonfinite operator actions", "[cg][condition]") {
    CountingMatrix<double> matrix(2);
    SetDiagonal<double>(matrix,{std::numeric_limits<double>::quiet_NaN(),2.});
    DiagonalPreconditioner<double> preconditioner({1.,1.});
    TPZFMatrix<double> rhs(2,1,1.), x(2,1,0.);
    TPZCGConditionEstimate<double> estimate;
    int64_t iterations = 10;
    double tolerance = 1.e-12;
    REQUIRE(CGComputeCondition<double>(matrix,x,rhs,preconditioner,nullptr,
                                        iterations,tolerance,0,estimate) == 2);
    REQUIRE(estimate.status == TPZCGStatus::NumericalFailure);
    REQUIRE(iterations == 0);
    REQUIRE_FALSE(estimate.valid);
    REQUIRE(std::isfinite(Norm(x)));
}

TEMPLATE_TEST_CASE("CG tridiagonal eigenvalue estimates preserve extreme scales",
                   "[cg][condition]", float, double) {
    using T = TestType;
    const T scale = GENERATE(T(1.e-15),T(1),T(1.e15));
    TPZCGConditionEstimate<T> estimate;
    // This two-dimensional operator has exact eigenvalues scale and 3*scale.
    REQUIRE(estimate.Append(T(.5)/scale,T(0)));
    REQUIRE(estimate.Append((T(2)/T(3))/scale,T(.25)));
    REQUIRE(estimate.ComputeEigenvalueEstimates());
    REQUIRE(estimate.valid);
    RequireRelative(estimate.lambdaMin,scale);
    RequireRelative(estimate.lambdaMax,T(3)*scale);
    RequireRelative(estimate.conditionNumber,T(3));
}

TEST_CASE("Invalid CG diagnostic coefficients latch failure until reset", "[cg][condition]") {
    TPZCGConditionEstimate<double> estimate;
    REQUIRE(estimate.Append(.5,0.));
    REQUIRE(estimate.Append(2./3.,.25));
    REQUIRE(estimate.ComputeEigenvalueEstimates());
    REQUIRE(estimate.valid);
    const auto originalDiagonal = estimate.diagonal;
    const auto originalOffDiagonal = estimate.offDiagonal;

    REQUIRE_FALSE(estimate.Append(-1.,.25));
    REQUIRE(estimate.diagonal == originalDiagonal);
    REQUIRE(estimate.offDiagonal == originalOffDiagonal);
    REQUIRE_FALSE(estimate.ComputeEigenvalueEstimates());
    REQUIRE_FALSE(estimate.valid);
    REQUIRE(std::isnan(estimate.conditionNumber));
    REQUIRE_FALSE(estimate.Append(.25,.25));
    REQUIRE(estimate.diagonal == originalDiagonal);
    REQUIRE(estimate.offDiagonal == originalOffDiagonal);

    estimate.Reset();
    REQUIRE(estimate.diagonal.empty());
    REQUIRE(estimate.offDiagonal.empty());
    REQUIRE(estimate.Append(.25,0.));
    REQUIRE(estimate.ComputeEigenvalueEstimates());
    REQUIRE(estimate.valid);
    RequireRelative(estimate.lambdaMin,4.);
    RequireRelative(estimate.lambdaMax,4.);
    RequireRelative(estimate.conditionNumber,1.);
}

TEST_CASE("Unrepresentable CG spectra do not overflow diagnostic arithmetic", "[cg][condition]") {
    const double limit = std::numeric_limits<double>::max();
    const double alpha = 1./limit;
    TPZCGConditionEstimate<double> estimate;
    std::feclearexcept(FE_ALL_EXCEPT);
    REQUIRE_FALSE(estimate.Append(alpha,0.));
    REQUIRE(std::fetestexcept(FE_OVERFLOW) == 0);
    REQUIRE(estimate.diagonal.empty());

    estimate.Reset();
    estimate.diagonal = {.9*limit,.9*limit};
    estimate.offDiagonal = {.2*limit};
    std::feclearexcept(FE_ALL_EXCEPT);
    REQUIRE_FALSE(estimate.ComputeEigenvalueEstimates());
    REQUIRE(std::fetestexcept(FE_OVERFLOW) == 0);
    REQUIRE_FALSE(estimate.valid);
    std::feclearexcept(FE_ALL_EXCEPT);
}
