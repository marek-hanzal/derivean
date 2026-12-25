#pragma once

#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnAtmosphere::detail {

// Pelagic carbonate lysocline and Carbonate Compensation Depth (Ridgwell & Zeebe 2005, EPSL 234; docs/credits.md).
inline constexpr double pelagicCarbonateWeightMultiplier = 0.18;
inline constexpr double pelagicCarbonateLysoclineDepthMeters = 2'800.0;
inline constexpr double pelagicCarbonateCompensationDepthMeters = 4'200.0;
inline constexpr double pelagicCarbonateLowerTemperatureKelvin = 274.0;
inline constexpr double pelagicCarbonateUpperTemperatureKelvin = 290.0;

// Calcite saturation factor Omega_calc(T, P_CO2) (Ridgwell & Zeebe 2005, EPSL 234) and photic shallow tropical reef
// habitat envelope (Kleypas, McManus & Menez 1999, American Zoologist 39; docs/credits.md).
inline constexpr double calciteSaturationSubstrateHalfSaturationPascals = 2.0;
inline constexpr double calciteAcidificationHalfSuppressionPascals = 8'000.0;
inline constexpr double calciteRetrogradeSolubilityColdTemperatureKelvin = 273.15;
inline constexpr double calciteRetrogradeSolubilityWarmTemperatureKelvin = 303.15;

inline constexpr double biogenicReefOxygenLowerPascals = 200.0;
inline constexpr double biogenicReefOxygenUpperPascals = 2'000.0;
inline constexpr double biogenicReefPhoticScaleDepthMeters = 22.0;
inline constexpr double biogenicReefDepthRollOffLowerMeters = 45.0;
inline constexpr double biogenicReefMaximumDepthMeters = 60.0;
inline constexpr double biogenicReefColdLowerTemperatureKelvin = 288.0;
inline constexpr double biogenicReefColdUpperTemperatureKelvin = 297.0;
inline constexpr double biogenicReefBleachingLowerTemperatureKelvin = 304.0;
inline constexpr double biogenicReefBleachingUpperTemperatureKelvin = 312.0;
inline constexpr double biogenicReefMudTurbidityScaleThicknessMeters = 25.0;
inline constexpr double biogenicReefPreferenceMultiplier = 10.0;

// Aerobic pelagic calcifiers (coccolithophores / foraminifera) in open oceans (> 40 m) above the 4,200 m CCD,
// outside polar diatom zones (< 277 K) and below hyperthermal bleaching (> 312 K).
inline constexpr double biogenicPelagicOxygenLowerPascals = 500.0;
inline constexpr double biogenicPelagicOxygenUpperPascals = 2'500.0;
inline constexpr double biogenicPelagicOpenOceanDepthLowerMeters = 40.0;
inline constexpr double biogenicPelagicOpenOceanDepthUpperMeters = 120.0;
inline constexpr double biogenicPelagicLowerTemperatureKelvin = 277.0;
inline constexpr double biogenicPelagicUpperTemperatureKelvin = 292.0;
inline constexpr double biogenicPelagicHotLowerTemperatureKelvin = 305.0;
inline constexpr double biogenicPelagicHotUpperTemperatureKelvin = 312.0;
inline constexpr double biogenicPelagicCalcifierMultiplier = 0.22;

// Smooth surface calcite saturation efficiency Omega_calc(T, P_CO2) in [0, 1]: thrives under moderate-to-low P_CO2
// (< 2,000 Pa), declines under hyper-CO2 ocean acidification (> 5,000 Pa), and reflects retrograde calcite solubility.
[[nodiscard]] inline double evaluateCalciteSaturationFactor(double surfaceTemperatureKelvin,
                                                            double carbonDioxidePartialPressurePascals) noexcept {
    if (!(carbonDioxidePartialPressurePascals > 0.0)) {
        return 0.0;
    }
    const double substrateAvailability =
        carbonDioxidePartialPressurePascals /
        (carbonDioxidePartialPressurePascals + calciteSaturationSubstrateHalfSaturationPascals);
    const double acidificationRatio = carbonDioxidePartialPressurePascals / calciteAcidificationHalfSuppressionPascals;
    const double acidificationSuppression = 1.0 / (1.0 + acidificationRatio * acidificationRatio);
    const double temperatureSolubilityFactor =
        0.80 + 0.25 * math::evaluateSmoothStep(calciteRetrogradeSolubilityColdTemperatureKelvin,
                                               calciteRetrogradeSolubilityWarmTemperatureKelvin,
                                               surfaceTemperatureKelvin);
    return std::clamp(substrateAvailability * acidificationSuppression * temperatureSolubilityFactor, 0.0, 1.0);
}

// Kleypas, McManus & Menez (1999) photic shallow tropical coral-reef calcification weight per unit area.
[[nodiscard]] inline double evaluateBiogenicReefDepositionWeight(double waterDepthMeters,
                                                                 double surfaceTemperatureKelvin,
                                                                 double surfaceIceFraction,
                                                                 double fineSiliciclasticThicknessMeters,
                                                                 double oxygenPartialPressurePascals,
                                                                 double carbonDioxidePartialPressurePascals) noexcept {
    if (!(waterDepthMeters > 0.0) || waterDepthMeters >= biogenicReefMaximumDepthMeters ||
        surfaceTemperatureKelvin <= biogenicReefColdLowerTemperatureKelvin ||
        surfaceTemperatureKelvin >= biogenicReefBleachingUpperTemperatureKelvin ||
        oxygenPartialPressurePascals <= biogenicReefOxygenLowerPascals) {
        return 0.0;
    }
    const double iceFreeFactor = 1.0 - std::clamp(surfaceIceFraction, 0.0, 1.0);
    if (!(iceFreeFactor > 0.0)) {
        return 0.0;
    }
    const double aerobicReefGate = math::evaluateSmoothStep(
        biogenicReefOxygenLowerPascals, biogenicReefOxygenUpperPascals, oxygenPartialPressurePascals);
    const double calciteSaturation =
        evaluateCalciteSaturationFactor(surfaceTemperatureKelvin, carbonDioxidePartialPressurePascals);
    const double photicAttenuation = std::exp(-waterDepthMeters / biogenicReefPhoticScaleDepthMeters) *
                                     (1.0 - math::evaluateSmoothStep(biogenicReefDepthRollOffLowerMeters,
                                                                     biogenicReefMaximumDepthMeters, waterDepthMeters));
    const double thermalSuitability =
        math::evaluateSmoothStep(biogenicReefColdLowerTemperatureKelvin, biogenicReefColdUpperTemperatureKelvin,
                                 surfaceTemperatureKelvin) *
        (1.0 - math::evaluateSmoothStep(biogenicReefBleachingLowerTemperatureKelvin,
                                        biogenicReefBleachingUpperTemperatureKelvin, surfaceTemperatureKelvin));
    const double clampedFineThickness = std::max(0.0, fineSiliciclasticThicknessMeters);
    const double turbidityClearance =
        std::exp(-std::min(clampedFineThickness / biogenicReefMudTurbidityScaleThicknessMeters, 40.0));
    return biogenicReefPreferenceMultiplier * aerobicReefGate * calciteSaturation * iceFreeFactor * photicAttenuation *
           thermalSuitability * turbidityClearance;
}

// Ridgwell & Zeebe (2005) aerobic pelagic calcifier (coccolithophore/foraminifera) rain above the 4,200 m CCD.
[[nodiscard]] inline double evaluateBiogenicPelagicCalcifierWeight(
    double waterDepthMeters, double surfaceTemperatureKelvin, double surfaceIceFraction,
    double oxygenPartialPressurePascals, double carbonDioxidePartialPressurePascals) noexcept {
    if (waterDepthMeters <= biogenicPelagicOpenOceanDepthLowerMeters ||
        waterDepthMeters >= pelagicCarbonateCompensationDepthMeters ||
        surfaceTemperatureKelvin <= biogenicPelagicLowerTemperatureKelvin ||
        surfaceTemperatureKelvin >= biogenicPelagicHotUpperTemperatureKelvin ||
        oxygenPartialPressurePascals <= biogenicPelagicOxygenLowerPascals) {
        return 0.0;
    }
    const double iceFreeFactor = 1.0 - std::clamp(surfaceIceFraction, 0.0, 1.0);
    if (!(iceFreeFactor > 0.0)) {
        return 0.0;
    }
    const double openOceanDepthFactor = math::evaluateSmoothStep(
        biogenicPelagicOpenOceanDepthLowerMeters, biogenicPelagicOpenOceanDepthUpperMeters, waterDepthMeters);
    const double aerobicPelagicGate = math::evaluateSmoothStep(
        biogenicPelagicOxygenLowerPascals, biogenicPelagicOxygenUpperPascals, oxygenPartialPressurePascals);
    const double calciteSaturation =
        evaluateCalciteSaturationFactor(surfaceTemperatureKelvin, carbonDioxidePartialPressurePascals);
    const double lysoclineRetention =
        1.0 - math::evaluateSmoothStep(pelagicCarbonateLysoclineDepthMeters, pelagicCarbonateCompensationDepthMeters,
                                       waterDepthMeters);
    const double thermalSuitability =
        math::evaluateSmoothStep(biogenicPelagicLowerTemperatureKelvin, biogenicPelagicUpperTemperatureKelvin,
                                 surfaceTemperatureKelvin) *
        (1.0 - math::evaluateSmoothStep(biogenicPelagicHotLowerTemperatureKelvin,
                                        biogenicPelagicHotUpperTemperatureKelvin, surfaceTemperatureKelvin));
    return biogenicPelagicCalcifierMultiplier * openOceanDepthFactor * aerobicPelagicGate * calciteSaturation *
           iceFreeFactor * lysoclineRetention * thermalSuitability;
}

} // namespace derivean::simulation::columnAtmosphere::detail
