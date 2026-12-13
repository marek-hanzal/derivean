#include "plate-bending/fn/BendMotion.hpp"

#include "compressive-yield/fn/CompressiveYield.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::simulation::planet {
namespace {

bool positiveFinite(double value) noexcept {
    return value > 0. && std::isfinite(value);
}

bool validReach(double reach, double radius) noexcept {
    return positiveFinite(radius) && reach >= 0. && reach <= radius;
}

bool validLoading(const BendLoading& loading) noexcept {
    return validReach(loading.reachMeters, loading.bendRadiusMeters) && std::isfinite(loading.compressionPascals) &&
           loading.connectedFraction >= 0. && loading.connectedFraction <= 1. &&
           positiveFinite(loading.thicknessMeters) && std::isfinite(loading.stepHeightMeters) &&
           loading.stepHeightMeters >= 0. && positiveFinite(loading.viscosityPascalSeconds) &&
           std::isfinite(loading.densityContrastKilogramsPerCubicMeter) &&
           positiveFinite(loading.densityKilogramsPerCubicMeter) &&
           positiveFinite(loading.gravityMetersPerSecondSquared) && std::isfinite(loading.shorteningMeters) &&
           std::isfinite(loading.slidingMeters) && positiveFinite(loading.durationSeconds);
}

// Pressure p(y) = weight * min(y, thickness) on a displaced strip. The
// integrated work to admit one more square metre is a force per unit width.
double frontResistance(double reach, double radius, double thickness, double weight) noexcept {
    const double depression = 0.5 * (reach / radius) * reach;
    const double supported = std::min(depression, thickness);
    return weight * supported * (depression - 0.5 * supported);
}

// Hold shortening and the material response fixed over this physical interval.
// The remaining drive decreases strictly. Bracket by the available work at
// the opening and the smaller displacement limits. Keep the admissible end.
double limitedAdvance(const BendLoading& loading, double thickness, double weight, double excess,
                      double resistancePerMeter, double bound) noexcept {
    const auto resistance = [&](double advance) {
        return frontResistance(loading.reachMeters + advance, loading.bendRadiusMeters, thickness, weight);
    };
    const double opening = resistance(0.);
    if (opening >= excess) {
        return 0.;
    }
    const double available = excess - opening;
    double upper = std::min(bound, available / resistancePerMeter);
    const auto cost = [&](double advance) {
        return resistancePerMeter * advance + (resistance(advance) - opening);
    };
    if (cost(upper) <= available) {
        return upper;
    }
    double lower{};
    while (true) {
        const double middle = std::midpoint(lower, upper);
        if (middle == lower || middle == upper) {
            return lower;
        }
        if (cost(middle) <= available) {
            lower = middle;
        } else {
            upper = middle;
        }
    }
}

} // namespace

std::optional<double> bendLoadNewtonsPerMeter(double reachMeters, double radiusMeters, double equivalentThicknessMeters,
                                              double pressureGradientPascalsPerMeter) noexcept {
    if (!validReach(reachMeters, radiusMeters) ||
        !(equivalentThicknessMeters >= 0. && std::isfinite(equivalentThicknessMeters)) ||
        !positiveFinite(pressureGradientPascalsPerMeter)) {
        return {};
    }
    const double drop = (0.5 * reachMeters / radiusMeters) * reachMeters;
    // Integrate p over the actual reach. Beyond the intersection with the
    // underside only the weight of the surviving material can be supported.
    double area = drop * (reachMeters / 3.);
    if (drop > equivalentThicknessMeters) {
        const double crossing = reachMeters * std::sqrt(equivalentThicknessMeters / drop);
        area = equivalentThicknessMeters * (reachMeters - (2. / 3.) * crossing);
    }
    const double force = pressureGradientPascalsPerMeter * area;
    if (!std::isfinite(force)) {
        return {};
    }
    return force;
}

std::optional<BendMotion> bendMotion(const BendLoading& loading) noexcept {
    if (!validLoading(loading)) {
        return {};
    }
    const double contact = loading.connectedFraction;
    const double shortening = loading.shorteningMeters;
    if (shortening <= 0. || loading.densityContrastKilogramsPerCubicMeter <= 0. || contact == 0.) {
        return BendMotion{};
    }
    const double weight = loading.densityKilogramsPerCubicMeter * loading.gravityMetersPerSecondSquared;
    const auto failure = compressiveYield(loading.compressionPascals, contact, loading.thicknessMeters, weight);
    if (!failure) {
        return {};
    }
    const double step = loading.stepHeightMeters;
    const double thickness = failure->depthMeters - step;
    if (thickness <= 0.) {
        return BendMotion{};
    }
    // Rock above the common contact cannot pass under the adjacent lip.
    double resistance = failure->resistanceNewtonsPerMeter;
    if (step > 0.) {
        const auto exposed = compressiveYield(loading.compressionPascals, contact, step, weight);
        if (!exposed) {
            return {};
        }
        resistance -= exposed->resistanceNewtonsPerMeter;
    }
    const double applied = thickness * loading.compressionPascals;
    // A unit of horizontal advance on the maximum-shear plane travels sqrt(2)
    // units down dip. Any motion along strike also spends work on that plane.
    const double pathRatio = std::hypot(1., (loading.slidingMeters / std::numbers::sqrt2) / shortening);
    const double excess = applied - resistance * pathRatio;
    if (!(excess > 0.)) {
        return BendMotion{};
    }

    // Li & Gurnis (2023), equations 1–3. Two changes in curvature of 1/R
    // across a distance R each. Conrad & Hager (1999), equation 26, gives
    // the same cube dependence. The chosen shoulder shape is a game assumption.
    const double radius = loading.bendRadiusMeters;
    const double ratio = thickness / radius;
    const double bending = (2. / 3.) * loading.viscosityPascalSeconds * ratio * ratio * ratio;
    const double stiffness = bending / loading.durationSeconds;
    const double approach = shortening * contact;
    const double total = applied / approach + stiffness;
    // Integrate the difference in gravitational pressure over the engaged
    // depth. Only this asymmetry can select a direction from symmetric contact.
    const double bias = 0.5 * loading.densityContrastKilogramsPerCubicMeter * loading.gravityMetersPerSecondSquared *
                        thickness * thickness;
    if (!positiveFinite(stiffness) || !positiveFinite(total) || !positiveFinite(bias)) {
        return {};
    }
    const double bound = std::min({approach, radius - loading.reachMeters, bias / stiffness});
    const double advance = limitedAdvance(loading, thickness, weight, excess, total, bound);
    return BendMotion{advance, thickness, failure->depthMeters, stiffness * advance};
}

} // namespace derivean::simulation::planet
