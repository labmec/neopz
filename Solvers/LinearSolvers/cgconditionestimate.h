/**
 * @file
 * @brief Scalar Lanczos diagnostics collected during preconditioned CG.
 */
#ifndef PZ_CG_CONDITION_ESTIMATE_H
#define PZ_CG_CONDITION_ESTIMATE_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

enum class TPZCGStatus {
    NotStarted, Converged, IterationLimit, InvalidInput,
    NonPositivePreconditioner, NonPositiveCurvature, NumericalFailure
};

/**
 * @brief Ritz estimates for CG with a fixed symmetric positive definite preconditioner.
 *
 * The tridiagonal matrix represents the explored Krylov space of the symmetric
 * preconditioned operator. Its extreme eigenvalue ratio is an estimate, not a
 * bound on the full condition number: eigenmodes absent from the initial residual
 * may never be observed. No search vectors or applications of the operator are
 * needed by these diagnostics. Storage is linear in the number of iterations.
 *
 * Diagnostic validity is independent of the CG termination status. In particular,
 * a useful estimate can be available when CG reaches its iteration limit.
 */
template<class TReal>
struct TPZCGConditionEstimate {
    static_assert(std::is_floating_point<TReal>::value,
                  "CG condition estimates require a real floating-point type");

    std::vector<TReal> diagonal;
    std::vector<TReal> offDiagonal;
    TReal lambdaMin = std::numeric_limits<TReal>::quiet_NaN();
    TReal lambdaMax = std::numeric_limits<TReal>::quiet_NaN();
    TReal conditionNumber = std::numeric_limits<TReal>::quiet_NaN();
    bool valid = false;
    TPZCGStatus status = TPZCGStatus::NotStarted;
    int64_t iterations = 0;

    void Reset() {
        diagonal.clear();
        offDiagonal.clear();
        Invalidate();
        status = TPZCGStatus::NotStarted;
        iterations = 0;
        fPreviousAlpha = std::numeric_limits<TReal>::quiet_NaN();
        fFailed = false;
    }

    /**
     * @brief Record one completed CG iteration; beta is zero on the first one.
     * Invalid coefficients leave both vectors unchanged and disable subsequent
     * estimates until Reset(), so a partial spectrum cannot look complete.
     */
    bool Append(TReal alpha, TReal beta) {
        Invalidate();
        if (fFailed) return false;
        if (!std::isfinite(alpha) || alpha <= 0 || !std::isfinite(beta) || beta < 0 ||
            (diagonal.empty() && beta != 0)) return Fail();
        const long double a = alpha, b = beta;
        const auto limit = static_cast<long double>(std::numeric_limits<TReal>::max());
        // Rounded equality can still overflow when taking the reciprocal.
        if (a <= 1.L / limit) return Fail();
        long double d = 1.L / a;
        long double e = 0;
        if (!diagonal.empty()) {
            const long double previous = fPreviousAlpha;
            const long double rootBeta = std::sqrt(b);
            if (previous < 1 && (b >= limit * previous || rootBeta >= limit * previous)) return Fail();
            const long double correction = b / previous;
            if (correction >= limit - d) return Fail();
            d += correction;
            e = rootBeta / previous;
        }
        if (!std::isfinite(d) || d <= 0 || d > limit ||
            !std::isfinite(e) || e < 0 || e > limit) return Fail();
        const TReal nextDiagonal = static_cast<TReal>(d);
        if (nextDiagonal <= 0) return Fail();
        if (!diagonal.empty()) offDiagonal.push_back(static_cast<TReal>(e));
        diagonal.push_back(nextDiagonal);
        fPreviousAlpha = alpha;
        iterations = static_cast<int64_t>(diagonal.size());
        return true;
    }

    /**
     * @brief Compute only the two extreme Ritz values, without LAPACK.
     * Scaled Sturm bisection uses linear workspace and avoids dense eigenproblems.
     * Unrepresentable or nonpositive spectra are reported as unavailable.
     */
    bool ComputeEigenvalueEstimates() {
        Invalidate();
        const auto n = diagonal.size();
        if (fFailed || n == 0 || offDiagonal.size() != n - 1) return false;
        long double scale = 0;
        bool uncoupled = true;
        for (TReal d : diagonal) {
            if (!std::isfinite(d) || d <= 0) return false;
            scale = std::max(scale, static_cast<long double>(d));
        }
        for (TReal e : offDiagonal) {
            if (!std::isfinite(e)) return false;
            scale = std::max(scale, std::abs(static_cast<long double>(e)));
            uncoupled = uncoupled && e == 0;
        }
        if (uncoupled) {
            const auto extrema = std::minmax_element(diagonal.begin(), diagonal.end());
            return Publish(*extrema.first, *extrema.second);
        }
        std::vector<long double> d(n), e(n - 1);
        for (std::size_t i = 0; i < n; ++i) d[i] = static_cast<long double>(diagonal[i]) / scale;
        for (std::size_t i = 0; i + 1 < n; ++i) e[i] = static_cast<long double>(offDiagonal[i]) / scale;

        long double lower = d[0], upper = d[0];
        for (std::size_t i = 0; i < n; ++i) {
            const long double radius = (i ? std::abs(e[i - 1]) : 0.L) +
                                      (i + 1 < n ? std::abs(e[i]) : 0.L);
            lower = std::min(lower, d[i] - radius);
            upper = std::max(upper, d[i] + radius);
        }
        const long double padding = 16.L * std::numeric_limits<long double>::epsilon() *
                                    std::max(std::abs(lower), std::abs(upper));
        lower = std::nextafter(lower - padding, -std::numeric_limits<long double>::infinity());
        upper = std::nextafter(upper + padding, std::numeric_limits<long double>::infinity());
        const long double smallest = Bisect(d, e, lower, upper, 1);
        const long double largest = Bisect(d, e, lower, upper, n);
        const long double limit = std::numeric_limits<TReal>::max();
        if (!std::isfinite(smallest) || smallest <= 0 || !std::isfinite(largest) ||
            largest < smallest || (largest > 1 && scale >= limit / largest)) return false;
        return Publish(smallest * scale, largest * scale);
    }

private:
    TReal fPreviousAlpha = std::numeric_limits<TReal>::quiet_NaN();
    bool fFailed = false;

    void Invalidate() {
        valid = false;
        lambdaMin = lambdaMax = conditionNumber = std::numeric_limits<TReal>::quiet_NaN();
    }
    bool Fail() { fFailed = true; return false; }

    bool Publish(long double minimum, long double maximum) {
        const long double limit = std::numeric_limits<TReal>::max();
        if (!std::isfinite(minimum) || minimum <= 0 || !std::isfinite(maximum) || maximum < minimum ||
            maximum > limit || (minimum < 1 && maximum >= minimum * limit)) return false;
        const long double ratio = maximum / minimum;
        if (!std::isfinite(ratio) || ratio > limit) return false;
        const TReal resultMin = static_cast<TReal>(minimum);
        const TReal resultMax = static_cast<TReal>(maximum);
        if (resultMin <= 0 || !std::isfinite(resultMin) || !std::isfinite(resultMax)) return false;
        lambdaMin = resultMin;
        lambdaMax = resultMax;
        conditionNumber = static_cast<TReal>(ratio);
        valid = true;
        return true;
    }

    static std::size_t CountBelow(const std::vector<long double> &d,
                                  const std::vector<long double> &e, long double shift) {
        // Scaling makes |e| <= 1. This floor prevents division overflow while
        // retaining relative resolution far below ordinary machine epsilon.
        const long double pivotMinimum = 16.L * std::numeric_limits<long double>::min();
        long double pivot = d[0] - shift;
        std::size_t count = 0;
        for (std::size_t i = 0; i < d.size(); ++i) {
            if (i) pivot = d[i] - shift - e[i - 1] * (e[i - 1] / pivot);
            if (std::abs(pivot) < pivotMinimum) pivot = -pivotMinimum;
            if (pivot <= 0) ++count;
        }
        return count;
    }

    static long double Bisect(const std::vector<long double> &d,
                              const std::vector<long double> &e,
                              long double lower, long double upper, std::size_t index) {
        const long double tolerance = 8.L * std::numeric_limits<long double>::epsilon();
        // This also covers eigenvalues close to the smallest representable value.
        const int maximumSteps = std::numeric_limits<long double>::max_exponent +
                                 std::numeric_limits<long double>::digits + 8;
        for (int step = 0; step < maximumSteps; ++step) {
            const long double middle = lower + (upper - lower) / 2.L;
            if (middle == lower || middle == upper) break;
            if (CountBelow(d, e, middle) < index) lower = middle;
            else upper = middle;
            if (upper - lower <= tolerance * std::max(std::abs(lower), std::abs(upper))) break;
        }
        return lower + (upper - lower) / 2.L;
    }
};

#endif // PZ_CG_CONDITION_ESTIMATE_H
