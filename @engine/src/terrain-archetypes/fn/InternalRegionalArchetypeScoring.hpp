#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <array>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline std::array<double, archetypeIdentifierCount> evaluateRegionalArchetypeAffinities(
    const WorldArchetypeContext& worldContext, const ArchetypeDebugSettings& debugSettings) noexcept {
    const double temperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const double liquidFraction = sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction);
    const double waterDepthMeters = sanitizeNonNegativeDouble(worldContext.waterDepthMeters);
    const double elevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double crustalTotalThicknessMeters = sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters);
    const double brittleDamage = sanitizeClampedUnitDouble(worldContext.brittleDamage);
    const double localSlopeGradient = sanitizeNonNegativeDouble(worldContext.localSlopeGradient);

    double moltenAffinity = 0.0;
    if (isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::MoltenSilicateOcean) &&
        temperatureKelvin >= minimumMoltenSurfaceTemperatureKelvin) {
        const double temperatureGate = evaluateHermiteSmoothStep(
            minimumMoltenSurfaceTemperatureKelvin,
            minimumMoltenSurfaceTemperatureKelvin + moltenTemperatureGateSpanKelvin, temperatureKelvin);
        const double meltSignal = evaluateHermiteSmoothStep(moltenSilicateMinimumLiquidFraction,
                                                            moltenSilicateFullLiquidFraction, liquidFraction);
        const double superSolidusSignal = evaluateHermiteSmoothStep(
            silicateSolidusTemperatureKelvin, silicateLiquidusTemperatureKelvin, temperatureKelvin);
        moltenAffinity = std::clamp(temperatureGate * std::max(meltSignal, superSolidusSignal), 0.0, 1.0);
    }

    double waterAffinity = 0.0;
    if (isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::LiquidWaterOcean) &&
        waterDepthMeters >= liquidWaterMinimumDepthMeters && temperatureKelvin < liquidWaterSupercriticalCutoffKelvin) {
        const double depthSignal =
            evaluateHermiteSmoothStep(liquidWaterMinimumDepthMeters, liquidWaterFullDepthMeters, waterDepthMeters);
        const double subcriticalGate =
            1.0 - evaluateHermiteSmoothStep(liquidWaterSupercriticalCutoffKelvin -
                                                liquidWaterSupercriticalTransitionSpanKelvin,
                                            liquidWaterSupercriticalCutoffKelvin, temperatureKelvin);
        waterAffinity = std::clamp(depthSignal * subcriticalGate * (1.0 - moltenAffinity), 0.0, 1.0);
    }

    const double coarseSiliciclasticMeters = sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters);
    const double fineSiliciclasticMeters = sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters);
    const double carbonateMeters = sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
    const double sedimentThicknessMeters = coarseSiliciclasticMeters + fineSiliciclasticMeters + carbonateMeters;
    const double lithificationFraction = sanitizeClampedUnitDouble(worldContext.sedimentLithificationFraction);

    double orogenicAffinity = 0.0;
    if (isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::OrogenicFoldBelt) &&
        waterDepthMeters < liquidWaterMinimumDepthMeters) {
        const double elevationSignal = evaluateHermiteSmoothStep(550.0, 1'400.0, elevationMeters);
        const double highSummitSignal = evaluateHermiteSmoothStep(1'250.0, 2'200.0, elevationMeters);
        const double crustThicknessSignal = evaluateHermiteSmoothStep(36'500.0, 45'000.0, crustalTotalThicknessMeters);
        const double deformationSignal = std::max(evaluateHermiteSmoothStep(0.08, 0.35, brittleDamage),
                                                  evaluateHermiteSmoothStep(0.015, 0.045, localSlopeGradient));
        orogenicAffinity =
            std::clamp(std::max(highSummitSignal, elevationSignal * std::max(crustThicknessSignal, deformationSignal)) *
                           (1.0 - moltenAffinity) * (1.0 - waterAffinity),
                       0.0, 1.0);
    }

    double stratifiedIncisionAffinity = 0.0;
    if (isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::StratifiedFluvialIncision) &&
        waterDepthMeters < liquidWaterMinimumDepthMeters && sedimentThicknessMeters > 18.0 &&
        lithificationFraction > 0.35 && elevationMeters > 100.0 && temperatureKelvin > 268.0) {
        const double sedimentSignal = evaluateHermiteSmoothStep(18.0, 95.0, sedimentThicknessMeters);
        const double lithificationSignal = evaluateHermiteSmoothStep(0.35, 0.68, lithificationFraction);
        const double plateauElevationSignal = evaluateHermiteSmoothStep(100.0, 420.0, elevationMeters);
        const double highOrogenSuppression = 1.0 - 0.85 * evaluateHermiteSmoothStep(1'500.0, 2'300.0, elevationMeters);
        const double warmSurfaceGate = evaluateHermiteSmoothStep(268.0, 278.0, temperatureKelvin);
        stratifiedIncisionAffinity =
            std::clamp(sedimentSignal * lithificationSignal * plateauElevationSignal * highOrogenSuppression *
                           warmSurfaceGate * (1.0 - moltenAffinity) * (1.0 - waterAffinity) *
                           (1.0 - 0.85 * orogenicAffinity),
                       0.0, 1.0);
        // Suppress residual low-deformation orogenic overlap on flat lithified sedimentary plateaus below 1,500 m.
        const double gentlePlateauShield = (1.0 - evaluateHermiteSmoothStep(0.10, 0.24, brittleDamage)) *
                                           (1.0 - evaluateHermiteSmoothStep(1'350.0, 1'750.0, elevationMeters));
        orogenicAffinity *= (1.0 - stratifiedIncisionAffinity * gentlePlateauShield);
    }

    // Quartz-arenite-dominant lithified sedimentary tablelands with moderate tectonic jointing (< 1,600 m).
    double jointedAreniteAffinity = 0.0;
    if (isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::JointedArenitePillarField) &&
        waterDepthMeters < liquidWaterMinimumDepthMeters && coarseSiliciclasticMeters >= 18.0 &&
        coarseSiliciclasticMeters >= fineSiliciclasticMeters * 1.15 && lithificationFraction >= 0.45 &&
        brittleDamage > 0.03 && elevationMeters >= 40.0 && elevationMeters < 1'600.0 && temperatureKelvin > 268.0) {
        const double coarseThicknessSignal = evaluateHermiteSmoothStep(18.0, 58.0, coarseSiliciclasticMeters);
        const double coarseDominanceRatio = coarseSiliciclasticMeters / std::max(sedimentThicknessMeters, 1.0e-6);
        const double coarseDominanceSignal = evaluateHermiteSmoothStep(0.48, 0.66, coarseDominanceRatio);
        const double lithificationSignal = evaluateHermiteSmoothStep(0.45, 0.70, lithificationFraction);
        const double tectonicJointingSignal = evaluateHermiteSmoothStep(0.03, 0.09, brittleDamage);
        const double elevationBandSignal = evaluateHermiteSmoothStep(40.0, 110.0, elevationMeters) *
                                           (1.0 - evaluateHermiteSmoothStep(1'300.0, 1'600.0, elevationMeters));
        const double warmSurfaceGate = evaluateHermiteSmoothStep(268.0, 278.0, temperatureKelvin);
        const double lowElevationOrogenShield = 1.0 - evaluateHermiteSmoothStep(1'100.0, 1'500.0, elevationMeters);
        jointedAreniteAffinity =
            std::clamp(coarseThicknessSignal * coarseDominanceSignal * lithificationSignal * tectonicJointingSignal *
                           elevationBandSignal * warmSurfaceGate * (1.0 - moltenAffinity) * (1.0 - waterAffinity) *
                           (1.0 - 0.85 * orogenicAffinity * (1.0 - lowElevationOrogenShield)),
                       0.0, 1.0);
        stratifiedIncisionAffinity *= (1.0 - jointedAreniteAffinity);
        orogenicAffinity *= (1.0 - jointedAreniteAffinity * lowElevationOrogenShield);
    }

    double glacialAffinity = 0.0;
    if (isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::GlacialCryosphereTrough) &&
        waterDepthMeters < liquidWaterMinimumDepthMeters && temperatureKelvin < 273.5) {
        const double coldGate = 1.0 - evaluateHermiteSmoothStep(264.0, 273.5, temperatureKelvin);
        const double surfaceIceFraction = sanitizeClampedUnitDouble(worldContext.surfaceIceFraction);
        const double snowMassPerSquareMeter = sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter);
        const double glacialErosionDepthMeters = sanitizeNonNegativeDouble(worldContext.glacialErosionDepthMeters);
        const double iceSignal = std::max({
            evaluateHermiteSmoothStep(0.12, 0.45, surfaceIceFraction),
            evaluateHermiteSmoothStep(240.0, 900.0, snowMassPerSquareMeter),
            evaluateHermiteSmoothStep(0.40, 4.0, glacialErosionDepthMeters),
        });
        glacialAffinity = std::clamp(coldGate * iceSignal * (1.0 - moltenAffinity) * (1.0 - waterAffinity), 0.0, 1.0);
        orogenicAffinity *= (1.0 - 0.85 * glacialAffinity);
        stratifiedIncisionAffinity *= (1.0 - 0.85 * glacialAffinity);
        jointedAreniteAffinity *= (1.0 - 0.85 * glacialAffinity);
    }

    const double coveredWeight = std::clamp(moltenAffinity + waterAffinity + orogenicAffinity +
                                                stratifiedIncisionAffinity + glacialAffinity + jointedAreniteAffinity,
                                            0.0, 1.0);
    double fallbackAffinity = 1.0 - coveredWeight;
    if (!isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::Fallback) && coveredWeight > 1.0e-6) {
        fallbackAffinity = 0.0;
    }

    std::array<double, archetypeIdentifierCount> affinities{};
    affinities[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)] = fallbackAffinity;
    affinities[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)] = moltenAffinity;
    affinities[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)] = waterAffinity;
    affinities[archetypeIdentifierIndex(ArchetypeIdentifier::OrogenicFoldBelt)] = orogenicAffinity;
    affinities[archetypeIdentifierIndex(ArchetypeIdentifier::StratifiedFluvialIncision)] = stratifiedIncisionAffinity;
    affinities[archetypeIdentifierIndex(ArchetypeIdentifier::GlacialCryosphereTrough)] = glacialAffinity;
    affinities[archetypeIdentifierIndex(ArchetypeIdentifier::JointedArenitePillarField)] = jointedAreniteAffinity;
    return affinities;
}

} // namespace derivean::engine::terrainArchetypes::detail
