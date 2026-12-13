#include "magma-cooling/fn/CoolMagma.hpp"

#include "magma-cooling/schema/MagmaCoolingSample.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::simulation::planet {
namespace {

// Delaney (1986), equations 5–7 and 12, constant properties. Integrate the Gaussian
// kernel over source and receiver strips of width b. The overlap at offset z is b - |z|.
// NIST DLMF 7.2.1 gives the error function in the resulting mean.
double retention(double widthMeters, double diffusivitySquareMetersPerSecond, double seconds) noexcept {
    if (seconds == 0.) {
        return 1.;
    }
    const double rootDiffusivity = std::sqrt(diffusivitySquareMetersPerSecond);
    const double rootSeconds = std::sqrt(seconds);
    double distance = rootDiffusivity * rootSeconds;
    if (distance < std::numeric_limits<double>::min()) {
        // Scale both lengths by the same exact power of two, recovering the full
        // significand even at the smallest subnormal. At widths over 1 m the
        // corresponding loss is smaller than 3e-308 and rounds away.
        if (widthMeters > 1.) {
            return 1.;
        }
        widthMeters *= 0x1p64;
        distance = (rootDiffusivity * 0x1p64) * rootSeconds;
    }
    // For x = b / (2 sqrt(diffusivity * time)) > 8 the neglected correction is
    // below exp(-64)/(8 sqrt(pi)). Divide in this direction to avoid overflow.
    if (widthMeters / 16. > distance) {
        return 1. - 2. * std::numbers::inv_sqrtpi * (distance / widthMeters);
    }
    const double argument = 0.5 * (widthMeters / distance);
    if (argument < 0x1p-26) {
        // First omitted relative term x²/6 is below 4e-17. Squaring x can underflow.
        return argument * std::numbers::inv_sqrtpi;
    }
    return std::erf(argument) + std::numbers::inv_sqrtpi * std::expm1(-argument * argument) / argument;
}

bool validExposure(double widthMeters, double diffusivitySquareMetersPerSecond, double seconds) noexcept {
    return widthMeters > 0. && std::isfinite(widthMeters) && diffusivitySquareMetersPerSecond > 0. &&
           std::isfinite(diffusivitySquareMetersPerSecond) && seconds >= 0. && std::isfinite(seconds);
}

MagmaCoolingSample sampleAt(const MagmaCoolingInput& input, double seconds) noexcept {
    const double retained = retention(input.widthMeters, input.diffusivitySquareMetersPerSecond, seconds);
    const double energy = std::lerp(input.hostJoulesPerKilogram, input.initialJoulesPerKilogram, retained);
    // All samples stay within the validated pressure interval [0, 10] GPa.
    const double pressure = seconds == 0. ? input.initialPressurePascals
                                          : input.initialPressurePascals * (1. - seconds / input.durationSeconds);
    return {seconds, energy, *silicateMeltingInterval(pressure)};
}

double onset(const MagmaCoolingSample& sample) noexcept {
    return silicateHeatCapacityJoulesPerKilogramKelvin * sample.interval.solidusKelvin;
}

double excess(const MagmaCoolingSample& sample) noexcept {
    return sample.joulesPerKilogram - onset(sample);
}

std::optional<MagmaCooling> state(const MagmaCoolingSample& sample) noexcept {
    const auto thermal = silicateThermalState(sample.joulesPerKilogram, sample.interval);
    if (!thermal) {
        return {};
    }
    return MagmaCooling{sample.seconds, sample.joulesPerKilogram, thermal->meltMassFraction,
                        thermal->temperatureKelvin};
}

// A convex excess has a single solid interval. Keep a liquid left and solid right
// all the way to adjacent binary64 times, even when the right endpoint is a second root.
MagmaCoolingSample crossing(const MagmaCoolingInput& input, MagmaCoolingSample left,
                            MagmaCoolingSample right) noexcept {
    // Near a second root, rounding can put a secant sample a few spacings
    // earlier on the liquid side. Require a solid sample clear of the root
    // and kernel rounding error before accelerating. Only the search order
    // changes. All phase decisions below still use the exact zero threshold.
    constexpr double relativeRoundoff = 16. * std::numeric_limits<double>::epsilon();
    const unsigned secantSteps = excess(right) < -relativeRoundoff * onset(right) ? 16U : 0U;

    // The Gaussian never exceeds its central value. Use the resulting R <= x/sqrt(pi)
    // to tighten a long bracket, especially when the width is microscopic.
    const double required = onset(right) - input.hostJoulesPerKilogram;
    if (required > 0.) {
        const double contrast = input.initialJoulesPerKilogram - input.hostJoulesPerKilogram;
        const double rootTime = input.widthMeters / std::sqrt(input.diffusivitySquareMetersPerSecond) *
                                (0.5 * std::numbers::inv_sqrtpi * contrast / required);
        const double bound = rootTime * rootTime;
        if (bound > left.seconds && bound < right.seconds) {
            const auto upper = sampleAt(input, bound);
            if (excess(upper) <= 0.) {
                right = upper;
            }
        }
    }

    // Try secants through successive samples (NIST DLMF 3.8.6). Fall back to bisection
    // on poor extrapolation, a flat chord or repeated steps too close to an endpoint.
    auto previous = left;
    auto current = right;
    for (unsigned iteration = 0;; ++iteration) {
        double trial = std::midpoint(left.seconds, right.seconds);
        if (trial == left.seconds || trial == right.seconds) {
            return right;
        }
        if (iteration < secantSteps && excess(current) != excess(previous)) {
            const double fraction = excess(current) / (excess(current) - excess(previous));
            double estimate = current.seconds - (current.seconds - previous.seconds) * fraction;
            // A rounded zero often spans a few adjacent times. Probe beyond
            // that rounding scale without changing the sign test.
            constexpr double offset = 8. * std::numeric_limits<double>::epsilon();
            if (estimate == right.seconds) {
                estimate *= 1. - offset;
            } else if (estimate == left.seconds) {
                estimate *= 1. + offset;
            }
            if (estimate > left.seconds && estimate < right.seconds) {
                trial = estimate;
            }
        }
        previous = current;
        current = sampleAt(input, trial);
        (excess(current) > 0. ? left : right) = current;
    }
}

// On a single solidus fit the energy excess is convex. The magnitude of the
// cooling rate is proportional to (1 - exp(-x²)) / sqrt(t), decreasing with t.
// The solidus is concave in pressure, hence also in time on this linear ascent.
std::optional<MagmaCoolingSample> firstSolid(const MagmaCoolingInput& input, MagmaCoolingSample left,
                                             MagmaCoolingSample right) noexcept {
    // Two liquid endpoints can enclose an arbitrarily short solid interval.
    // Discard only the outer part on the uphill side of a chord of the excess.
    while (right.joulesPerKilogram <= onset(left)) {
        if (excess(right) <= 0.) {
            return crossing(input, left, right);
        }
        const double middleSeconds = std::midpoint(left.seconds, right.seconds);
        if (middleSeconds == left.seconds || middleSeconds == right.seconds) {
            return {};
        }
        const auto middle = sampleAt(input, middleSeconds);
        if (excess(middle) <= 0.) {
            return crossing(input, left, middle);
        }
        const double earlierSeconds = std::midpoint(left.seconds, middleSeconds);
        if (earlierSeconds == left.seconds || earlierSeconds == middleSeconds) {
            left = middle;
            continue;
        }
        const auto earlier = sampleAt(input, earlierSeconds);
        if (excess(earlier) <= 0.) {
            return crossing(input, left, earlier);
        }
        if (excess(earlier) <= excess(middle)) {
            right = middle;
        } else {
            left = earlier;
        }
    }
    return {};
}

} // namespace

std::optional<double> magmaHeatRetention(double widthMeters, double diffusivitySquareMetersPerSecond,
                                         double seconds) noexcept {
    if (!validExposure(widthMeters, diffusivitySquareMetersPerSecond, seconds)) {
        return {};
    }
    return retention(widthMeters, diffusivitySquareMetersPerSecond, seconds);
}

std::optional<MagmaCooling> coolMagma(const MagmaCoolingInput& input) noexcept {
    if (!validExposure(input.widthMeters, input.diffusivitySquareMetersPerSecond, input.durationSeconds) ||
        !(input.initialJoulesPerKilogram >= input.hostJoulesPerKilogram &&
          std::isfinite(input.initialJoulesPerKilogram) && input.hostJoulesPerKilogram > 0. &&
          input.initialPressurePascals >= 0. && input.initialPressurePascals <= 10.e9)) {
        return {};
    }
    auto left = sampleAt(input, 0.);
    if (excess(left) <= 0. || input.durationSeconds == 0.) {
        return state(left);
    }
    const auto end = sampleAt(input, input.durationSeconds);
    // Both energy and onset decrease, so this one comparison can certify the whole passage.
    if (end.joulesPerKilogram > onset(left)) {
        return state(end);
    }
    // Split at the joins of the dry silicate solidus, in order of encounter.
    for (const double pressure : {5.e9, 2.7e9}) {
        if (pressure < input.initialPressurePascals) {
            const double fraction = (input.initialPressurePascals - pressure) / input.initialPressurePascals;
            const auto right = sampleAt(input, input.durationSeconds * fraction);
            if (const auto stop = firstSolid(input, left, right)) {
                return state(*stop);
            }
            left = right;
        }
    }
    return state(firstSolid(input, left, end).value_or(end));
}

} // namespace derivean::simulation::planet
