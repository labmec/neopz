/**
 * @file
 * @brief Preconditioned CG with a Lanczos estimate of the spectral condition number.
 */
#ifndef PZ_CGCOMPUTECONDITION_H
#define PZ_CGCOMPUTECONDITION_H

#include "TPZMatrixSolver.h"
#include "cgconditionestimate.h"
#include <cmath>
#include <limits>
#include <type_traits>

/**
 * Solve A*x=b for real SPD A using a fixed SPD preconditioner M (M.Solve
 * applies M^{-1}). Only one right-hand side is supported. Existing CG in cg.h
 * is unchanged; including this header and calling CGComputeCondition opts in.
 *
 * The estimate uses only CG's alpha/beta coefficients: O(k) additional storage
 * after k iterations, with no additional matrix or preconditioner applications.
 * At termination it estimates the extreme Ritz values of M^{-1/2} A M^{-1/2}.
 * Their ratio describes the explored Krylov space and can underestimate the
 * full spectral condition number, even after residual convergence.
 *
 * @param max_iter On input the iteration limit, on output completed iterations.
 * @param tol On input the nonnegative relative residual tolerance, on output
 * the final recursive residual norm divided by ||b|| (or by 1 when b is zero).
 * @param FromCurrent Use the supplied x when nonzero, otherwise start at zero.
 * @param estimate Caller-owned output, reset on every call. No spectrum is
 * available when no steps are completed. An iteration-limit exit may still
 * provide a valid Ritz estimate. Diagnostic overflow does not stop the solve.
 * @param residual Optional final recursive residual. It must not alias x or b;
 * x and b must also be distinct objects.
 * @return 0: converged; 1: iteration limit; 2: numerical/SPD breakdown;
 * 3: invalid input. estimate.status distinguishes breakdown causes.
 */
template<class TVar>
int CGComputeCondition(TPZMatrix<TVar> &A, TPZFMatrix<TVar> &x,
                       const TPZFMatrix<TVar> &b, TPZMatrixSolver<TVar> &M,
                       TPZFMatrix<TVar> *residual, int64_t &max_iter, RTVar &tol,
                       const int FromCurrent, TPZCGConditionEstimate<RTVar> &estimate)
{
    static_assert(std::is_floating_point<TVar>::value,
                  "CGComputeCondition supports real floating-point scalars.");
    using Real = typename real_type<TVar>::type;
    estimate.Reset();
    const int64_t limit = max_iter;
    const Real tolerance = tol;
    const int64_t n = A.Rows();
    auto finite = [](const TPZFMatrix<TVar> &v) {
        for (int64_t column = 0; column < v.Cols(); ++column)
            for (int64_t row = 0; row < v.Rows(); ++row)
                if (!std::isfinite(v(row, column))) return false;
        return true;
    };
    auto norm = [](const TPZFMatrix<TVar> &v) {
        Real value = 0.;
        for (int64_t row = 0; row < v.Rows(); ++row)
            value = std::hypot(value, v(row, 0));
        return value;
    };
    if (A.Cols() != n || b.Rows() != n || b.Cols() != 1 || limit < 0 ||
        !std::isfinite(tolerance) || tolerance < Real(0.) ||
        &x == &b || residual == &x || residual == &b || !finite(b) ||
        (FromCurrent && (x.Rows() != n || x.Cols() != 1 || !finite(x)))) {
        estimate.status = TPZCGStatus::InvalidInput;
        max_iter = 0;
        tol = std::numeric_limits<Real>::quiet_NaN();
        return 3;
    }

    TPZFMatrix<TVar> r, p, z, q;
    int64_t completed = 0;
    Real relativeResidual = std::numeric_limits<Real>::quiet_NaN();
    auto finish = [&](TPZCGStatus status, int code) {
        estimate.ComputeEigenvalueEstimates();
        estimate.status = status;
        estimate.iterations = completed;
        if (code == 2) {
            // Once an SPD assumption fails, prior Ritz values are not a
            // condition estimate for the supplied problem/preconditioner.
            estimate.valid = false;
            estimate.lambdaMin = estimate.lambdaMax = estimate.conditionNumber =
                std::numeric_limits<Real>::quiet_NaN();
        }
        max_iter = completed;
        tol = relativeResidual;
        if (residual) *residual = r;
        return code;
    };
    Real normb = norm(b);
    if (!std::isfinite(normb)) return finish(TPZCGStatus::NumericalFailure, 2);
    if (normb == Real(0.)) normb = Real(1.);
    if (FromCurrent) {
        A.MultAdd(x, b, r, TVar(-1.), TVar(1.));
    } else {
        x.Redim(n, 1);
        x.Zero();
        r = b;
    }
    if (r.Rows() != n || r.Cols() != 1 || !finite(r))
        return finish(TPZCGStatus::NumericalFailure, 2);
    relativeResidual = norm(r) / normb;
    if (!std::isfinite(relativeResidual)) return finish(TPZCGStatus::NumericalFailure, 2);
    if (relativeResidual <= tolerance) return finish(TPZCGStatus::Converged, 0);

    TVar previousRho = 0.;
    for (int64_t iteration = 0; iteration < limit; ++iteration) {
        M.Solve(r, z);
        if (z.Rows() != n || z.Cols() != 1 || !finite(z))
            return finish(TPZCGStatus::NumericalFailure, 2);
        const TVar rho = Dot(r, z);
        if (!std::isfinite(rho)) return finish(TPZCGStatus::NumericalFailure, 2);
        if (rho <= TVar(0.)) return finish(TPZCGStatus::NonPositivePreconditioner, 2);
        const TVar beta = iteration == 0 ? TVar(0.) : rho / previousRho;
        if (!std::isfinite(beta)) return finish(TPZCGStatus::NumericalFailure, 2);
        if (iteration == 0) p = z;
        else p.TimesBetaPlusZ(beta, z);
        if (!finite(p)) return finish(TPZCGStatus::NumericalFailure, 2);

        A.Multiply(p, q);
        if (q.Rows() != n || q.Cols() != 1 || !finite(q))
            return finish(TPZCGStatus::NumericalFailure, 2);
        const TVar curvature = Dot(p, q);
        if (!std::isfinite(curvature)) return finish(TPZCGStatus::NumericalFailure, 2);
        if (curvature <= TVar(0.)) return finish(TPZCGStatus::NonPositiveCurvature, 2);
        const TVar alpha = rho / curvature;
        if (!std::isfinite(alpha) || alpha <= TVar(0.))
            return finish(TPZCGStatus::NumericalFailure, 2);

        x.ZAXPY(alpha, p);
        r.ZAXPY(-alpha, q);
        if (!finite(x) || !finite(r)) return finish(TPZCGStatus::NumericalFailure, 2);
        ++completed;
        estimate.Append(alpha, beta);
        relativeResidual = norm(r) / normb;
        if (!std::isfinite(relativeResidual)) return finish(TPZCGStatus::NumericalFailure, 2);
        if (relativeResidual <= tolerance) return finish(TPZCGStatus::Converged, 0);
        previousRho = rho;
    }
    return finish(TPZCGStatus::IterationLimit, 1);
}

#endif // PZ_CGCOMPUTECONDITION_H
