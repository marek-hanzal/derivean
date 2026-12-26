#pragma once

#include "surface-relief/schema/SurfaceProcessPointSample.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceExplorer {

// Scale-honesty bridge for soil-mantled vegetated hillslopes (Roering, Kirchner & Dietrich 1999, WRR 35(3):853-870;
// Gabet, Reichman & Seabloom 2003, AREPS 31:249-273; Dietrich et al. 2003; docs/credits.md):
// At 10 m-5 km terrain scale, diffusive bioturbation creep rounds vegetated soil-mantled ridge crests and damps
// jagged badland sub-ridges and rills into smooth convex rolling hills, while bare arid badlands (B == 0 or thin soil),
// glaciated alpine peaks, and steep exposed bedrock canyon cliffs stay sharp.
inline constexpr double vegetatedHillslopeLowerSoilThicknessMeters = 0.08;
inline constexpr double vegetatedHillslopeUpperSoilThicknessMeters = 0.65;
inline constexpr double vegetatedHillslopeLowerBiomassKilogramsPerSquareMeter = 0.25;
inline constexpr double vegetatedHillslopeUpperBiomassKilogramsPerSquareMeter = 2.50;
inline constexpr double vegetatedHillslopeCliffLowerMacroSlope = 0.08;
inline constexpr double vegetatedHillslopeCliffUpperMacroSlope = 0.25;
inline constexpr double vegetatedHillslopeLocalCliffLowerSlope = 0.38;
inline constexpr double vegetatedHillslopeLocalCliffUpperSlope = 0.68;
inline constexpr double vegetatedHillslopeGlacierLowerFraction = 0.25;
inline constexpr double vegetatedHillslopeGlacierUpperFraction = 0.70;
inline constexpr double vegetatedHillslopeCanyonExposureLowerBound = 0.20;
inline constexpr double vegetatedHillslopeCanyonExposureUpperBound = 0.65;

inline constexpr double vegetatedHillslopeRidgeSharpnessReduction = 0.62;
inline constexpr double vegetatedHillslopeRidgeAngularBlendReduction = 0.80;
inline constexpr double vegetatedHillslopeMesoSubRidgeReduction = 0.20;
inline constexpr double vegetatedHillslopeMediumSubRidgeReduction = 0.55;
inline constexpr double vegetatedHillslopeFineSubRidgeReduction = 0.82;
inline constexpr double vegetatedHillslopeRockCragReduction = 0.88;
inline constexpr double vegetatedHillslopeRockyShieldMicroReduction = 0.82;
inline constexpr double vegetatedHillslopeSecondaryScarpReduction = 0.45;
inline constexpr double vegetatedHillslopeBadlandGullyReduction = 0.82;

struct VegetatedHillslopeSmoothingContext {
    double soilMantleSmoothingWeight = 0.0;
    double orogenRidgeSharpnessScale = 1.0;
    double orogenRidgeAngularBlendScale = 1.0;
    double orogenMesoSubRidgeRetention = 1.0;
    double orogenMediumSubRidgeRetention = 1.0;
    double orogenFineSubRidgeRetention = 1.0;
    double rockCragRetention = 1.0;
    double rockyShieldMicroRetention = 1.0;
    double secondaryScarpRetention = 1.0;
    double badlandGullyRetention = 1.0;
    double valleyShoulderRoundingWeight = 0.0;
};

namespace detail {

[[nodiscard]] inline double evaluateHillslopeSmoothStep(double lowerEdge, double upperEdge, double value) noexcept {
    if (!std::isfinite(value) || value <= lowerEdge) {
        return 0.0;
    }
    if (value >= upperEdge) {
        return 1.0;
    }
    const double normalized = (value - lowerEdge) / (upperEdge - lowerEdge);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

} // namespace detail

// Evaluates continuous soil-mantled vegetated hillslope smoothing weight in [0, 1], with exact zero-cost early-out
// returning 0.0 whenever soil <= 0.08 m or biomass <= 0.25 kg C/m^2, and smooth suppression on steep cliffs/glaciers.
[[nodiscard]] inline double evaluateVegetatedHillslopeSmoothingWeight(
    double soilThicknessMeters, double vegetationBiomassKilogramsPerSquareMeter, double macroSlopeMagnitude,
    double equilibriumGlacierFraction, double canyonWallExposure = 0.0,
    double localTerrainSlopeMagnitude = 0.0) noexcept {
    if (!(soilThicknessMeters > vegetatedHillslopeLowerSoilThicknessMeters) ||
        !(vegetationBiomassKilogramsPerSquareMeter > vegetatedHillslopeLowerBiomassKilogramsPerSquareMeter)) {
        return 0.0;
    }
    const double soilWeight = detail::evaluateHillslopeSmoothStep(
        vegetatedHillslopeLowerSoilThicknessMeters, vegetatedHillslopeUpperSoilThicknessMeters, soilThicknessMeters);
    const double biomassWeight = detail::evaluateHillslopeSmoothStep(
        vegetatedHillslopeLowerBiomassKilogramsPerSquareMeter, vegetatedHillslopeUpperBiomassKilogramsPerSquareMeter,
        vegetationBiomassKilogramsPerSquareMeter);
    const double cliffSuppression = 1.0 - detail::evaluateHillslopeSmoothStep(vegetatedHillslopeCliffLowerMacroSlope,
                                                                              vegetatedHillslopeCliffUpperMacroSlope,
                                                                              std::max(0.0, macroSlopeMagnitude));
    const double localCliffSuppression =
        localTerrainSlopeMagnitude > vegetatedHillslopeLocalCliffLowerSlope
            ? (1.0 - detail::evaluateHillslopeSmoothStep(vegetatedHillslopeLocalCliffLowerSlope,
                                                         vegetatedHillslopeLocalCliffUpperSlope,
                                                         localTerrainSlopeMagnitude))
            : 1.0;
    const double glacierSuppression =
        1.0 - detail::evaluateHillslopeSmoothStep(vegetatedHillslopeGlacierLowerFraction,
                                                  vegetatedHillslopeGlacierUpperFraction,
                                                  std::clamp(equilibriumGlacierFraction, 0.0, 1.0));
    const double canyonSuppression =
        canyonWallExposure > vegetatedHillslopeCanyonExposureLowerBound
            ? (1.0 - detail::evaluateHillslopeSmoothStep(vegetatedHillslopeCanyonExposureLowerBound,
                                                         vegetatedHillslopeCanyonExposureUpperBound,
                                                         std::clamp(canyonWallExposure, 0.0, 1.0)))
            : 1.0;
    return soilWeight * biomassWeight * cliffSuppression * localCliffSuppression * glacierSuppression *
           canyonSuppression;
}

[[nodiscard]] inline VegetatedHillslopeSmoothingContext evaluateVegetatedHillslopeSmoothingContext(
    const SurfaceProcessPointSample& processSample, double canyonWallExposure = 0.0,
    double minimumMacroSlopeMagnitude = 0.0, double localTerrainSlopeMagnitude = 0.0) noexcept {
    if (!(static_cast<double>(processSample.soilThicknessMeters) > vegetatedHillslopeLowerSoilThicknessMeters) ||
        !(static_cast<double>(processSample.vegetationBiomassKilogramsPerSquareMeter) >
          vegetatedHillslopeLowerBiomassKilogramsPerSquareMeter)) {
        return {};
    }
    const double minimumMacroSlope =
        std::isfinite(minimumMacroSlopeMagnitude) ? std::max(0.0, minimumMacroSlopeMagnitude) : 0.0;
    const double safeLocalSlope =
        std::isfinite(localTerrainSlopeMagnitude) ? std::max(0.0, localTerrainSlopeMagnitude) : 0.0;
    const double macroSlope = std::max({std::isfinite(processSample.macroSlopeMagnitude)
                                            ? std::max(0.0, static_cast<double>(processSample.macroSlopeMagnitude))
                                            : 0.0,
                                        std::isfinite(processSample.topographicReliefSlope)
                                            ? std::max(0.0, static_cast<double>(processSample.topographicReliefSlope))
                                            : 0.0,
                                        minimumMacroSlope});
    const double glacierFraction =
        std::isfinite(processSample.equilibriumGlacierFraction)
            ? std::clamp(static_cast<double>(processSample.equilibriumGlacierFraction), 0.0, 1.0)
            : 0.0;
    const double weight = evaluateVegetatedHillslopeSmoothingWeight(
        static_cast<double>(processSample.soilThicknessMeters),
        static_cast<double>(processSample.vegetationBiomassKilogramsPerSquareMeter), macroSlope, glacierFraction,
        canyonWallExposure, safeLocalSlope);
    if (!(weight > 0.0)) {
        return {};
    }
    return VegetatedHillslopeSmoothingContext{
        .soilMantleSmoothingWeight = weight,
        .orogenRidgeSharpnessScale = 1.0 - vegetatedHillslopeRidgeSharpnessReduction * weight,
        .orogenRidgeAngularBlendScale = 1.0 - vegetatedHillslopeRidgeAngularBlendReduction * weight,
        .orogenMesoSubRidgeRetention = 1.0 - vegetatedHillslopeMesoSubRidgeReduction * weight,
        .orogenMediumSubRidgeRetention = 1.0 - vegetatedHillslopeMediumSubRidgeReduction * weight,
        .orogenFineSubRidgeRetention = 1.0 - vegetatedHillslopeFineSubRidgeReduction * weight,
        .rockCragRetention = 1.0 - vegetatedHillslopeRockCragReduction * weight,
        .rockyShieldMicroRetention = 1.0 - vegetatedHillslopeRockyShieldMicroReduction * weight,
        .secondaryScarpRetention = 1.0 - vegetatedHillslopeSecondaryScarpReduction * weight,
        .badlandGullyRetention = 1.0 - vegetatedHillslopeBadlandGullyReduction * weight,
        .valleyShoulderRoundingWeight = weight,
    };
}

} // namespace derivean::engine::surfaceExplorer
