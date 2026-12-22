#include "crustal-impacts/fn/BolideImpactPhysics.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {

double evaluateGiantImpactCookieCrackDamage(double radialDistanceMeters, double /*azimuthRadians*/,
                                            double rimRadiusMeters, double projectileDiameterMeters,
                                            double peakShockPressurePascals, double targetYieldStressPascals,
                                            std::uint64_t /*impactFractureSeed*/, double lithosphericPenetrationRatio,
                                            double solidCrustCompetenceFactor) noexcept {
    const double clampedCompetence = std::clamp(solidCrustCompetenceFactor, 0.0, 1.0);
    if (!(rimRadiusMeters > 0.0) || !(radialDistanceMeters >= 0.0) || !(clampedCompetence > 0.0)) {
        return 0.0;
    }
    const double normalizedRadius = radialDistanceMeters / rimRadiusMeters;
    if (normalizedRadius >= giantImpactFractureOuterRadiusMultiple) {
        return 0.0;
    }

    // Smooth C^1 physical through-lithosphere onset gated on transient-cavity penetration ratio d_tc / H_lith
    // (1.0 -> 1.45) and peak shock pressure (2 -> 10 GPa), starting continuously from exact 0.0.
    const double penetrationRamp =
        evaluateCubicSmoothstep(1.0, giantImpactPlateCrackingFullPenetrationRatio, lithosphericPenetrationRatio);
    const double peakShockRamp = evaluateCubicSmoothstep(giantImpactShockPressureOnsetPascals,
                                                         giantImpactShockPressureFullPascals, peakShockPressurePascals);
    const double throughLithosphereWeight = clampedCompetence * penetrationRamp * peakShockRamp;
    if (!(throughLithosphereWeight > 0.0)) {
        return 0.0;
    }

    // Pure axisymmetric Melosh (1989) spherical shock-wave pressure attenuation outside the isobaric core (r_0 ~=
    // 0.5 * L_p): brittle damage rises smoothly from 0 at P(r) <= sigma_y to full dynamic Hugoniot-elastic-limit
    // shattering (~200 * sigma_y) without any procedural 4-ray radial cookie-cutter wedges.
    const double isobaricCoreRadiusMeters = std::max(0.5 * projectileDiameterMeters, 500.0);
    const double shockPressureAtRadiusPascals =
        peakShockPressurePascals *
        std::pow(isobaricCoreRadiusMeters / std::max(radialDistanceMeters, isobaricCoreRadiusMeters), 1.87);
    const double safeYieldStress = std::max(targetYieldStressPascals, 1.0e6);
    const double shockOverpressureRatio = shockPressureAtRadiusPascals / safeYieldStress;
    if (!(shockOverpressureRatio > 1.0)) {
        return 0.0;
    }

    const double logOverpressure = std::log(shockOverpressureRatio);
    static const double logShatteringMultiple = std::log(rockShockDynamicShatteringYieldMultiple);
    const double shockFractureFraction = evaluateCubicSmoothstep(0.0, logShatteringMultiple, logOverpressure);
    const double outerFootprintTaper = evaluateQuinticTaper(
        std::clamp((normalizedRadius - 2.5) / (giantImpactFractureOuterRadiusMultiple - 2.5), 0.0, 1.0));
    return std::clamp(0.98 * throughLithosphereWeight * shockFractureFraction * outerFootprintTaper, 0.0, 0.98);
}

} // namespace derivean::simulation::crustalImpacts
