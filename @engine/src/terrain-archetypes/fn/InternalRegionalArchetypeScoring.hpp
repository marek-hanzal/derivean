// Cohesive regional archetype affinity competition (262 lines): evaluates coupled sea-level-relative affinities across
// fluid, cryosphere, tectonic, sedimentary, karst, humus, impact, and submerged-remainder regimes in one ordered pass.
#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalElevationAboveSeaLevel.hpp"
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
    const double elevationAboveSeaLevelMeters = computeElevationAboveSeaLevelMeters(worldContext);
    const double crustalTotalThicknessMeters = sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters);
    const double brittleDamage = sanitizeClampedUnitDouble(worldContext.brittleDamage);
    const double localSlopeGradient = sanitizeNonNegativeDouble(worldContext.localSlopeGradient);

    const auto isEnabled = [&](ArchetypeIdentifier identifier) noexcept {
        return isArchetypeEnabledInDebugSettings(debugSettings, identifier);
    };

    double moltenAffinity = 0.0;
    if (isEnabled(ArchetypeIdentifier::MoltenSilicateOcean) &&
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

    const bool isSubmergedLiquidWater = isEnabled(ArchetypeIdentifier::LiquidWaterOcean) &&
                                        waterDepthMeters >= liquidWaterMinimumDepthMeters &&
                                        temperatureKelvin < liquidWaterSupercriticalCutoffKelvin;
    double subcriticalWaterGate = 0.0;
    double waterAffinity = 0.0;
    if (isSubmergedLiquidWater) {
        const double depthSignal =
            evaluateHermiteSmoothStep(liquidWaterMinimumDepthMeters, liquidWaterFullDepthMeters, waterDepthMeters);
        subcriticalWaterGate = 1.0 - evaluateHermiteSmoothStep(liquidWaterSupercriticalCutoffKelvin -
                                                                   liquidWaterSupercriticalTransitionSpanKelvin,
                                                               liquidWaterSupercriticalCutoffKelvin, temperatureKelvin);
        waterAffinity = std::clamp(depthSignal * subcriticalWaterGate * (1.0 - moltenAffinity), 0.0, 1.0);
    }

    const bool canEvaluateTerrestrial = waterDepthMeters < liquidWaterFullDepthMeters;
    const double coarseSiliciclasticMeters = sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters);
    const double fineSiliciclasticMeters = sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters);
    const double carbonateMeters = sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
    const double sedimentThicknessMeters = coarseSiliciclasticMeters + fineSiliciclasticMeters + carbonateMeters;
    const double lithificationFraction = sanitizeClampedUnitDouble(worldContext.sedimentLithificationFraction);

    double orogenicAffinity = 0.0;
    if (isEnabled(ArchetypeIdentifier::OrogenicFoldBelt) && canEvaluateTerrestrial) {
        const double elevationSignal = evaluateHermiteSmoothStep(550.0, 1'400.0, elevationAboveSeaLevelMeters);
        const double highSummitSignal = evaluateHermiteSmoothStep(1'250.0, 2'200.0, elevationAboveSeaLevelMeters);
        const double crustThicknessSignal = evaluateHermiteSmoothStep(36'500.0, 45'000.0, crustalTotalThicknessMeters);
        const double deformationSignal = std::max(evaluateHermiteSmoothStep(0.08, 0.35, brittleDamage),
                                                  evaluateHermiteSmoothStep(0.015, 0.045, localSlopeGradient));
        orogenicAffinity =
            std::clamp(std::max(highSummitSignal, elevationSignal * std::max(crustThicknessSignal, deformationSignal)) *
                           (1.0 - moltenAffinity) * (1.0 - waterAffinity),
                       0.0, 1.0);
    }

    double stratifiedIncisionAffinity = 0.0;
    if (isEnabled(ArchetypeIdentifier::StratifiedFluvialIncision) && canEvaluateTerrestrial &&
        sedimentThicknessMeters > 18.0 && lithificationFraction > 0.35 && elevationAboveSeaLevelMeters >= -500.0 &&
        temperatureKelvin > 268.0) {
        const double sedimentSignal = evaluateHermiteSmoothStep(18.0, 95.0, sedimentThicknessMeters);
        const double lithificationSignal = evaluateHermiteSmoothStep(0.35, 0.68, lithificationFraction);
        const double plateauElevationSignal =
            evaluateHermiteSmoothStep(-500.0, -350.0, elevationAboveSeaLevelMeters) *
            (0.35 + 0.65 * evaluateHermiteSmoothStep(0.0, 320.0, elevationAboveSeaLevelMeters));
        const double highOrogenSuppression =
            1.0 - 0.85 * evaluateHermiteSmoothStep(1'500.0, 2'300.0, elevationAboveSeaLevelMeters);
        const double warmSurfaceGate = evaluateHermiteSmoothStep(268.0, 278.0, temperatureKelvin);
        stratifiedIncisionAffinity = std::clamp(sedimentSignal * lithificationSignal * plateauElevationSignal *
                                                    highOrogenSuppression * warmSurfaceGate * (1.0 - moltenAffinity) *
                                                    (1.0 - waterAffinity) * (1.0 - 0.85 * orogenicAffinity),
                                                0.0, 1.0);
        const double gentlePlateauShield =
            (1.0 - evaluateHermiteSmoothStep(0.10, 0.24, brittleDamage)) *
            (1.0 - evaluateHermiteSmoothStep(1'350.0, 1'750.0, elevationAboveSeaLevelMeters));
        orogenicAffinity *= (1.0 - stratifiedIncisionAffinity * gentlePlateauShield);
    }

    // Quartz-arenite-dominant lithified sedimentary tablelands with moderate tectonic jointing (< 1,600 m a.s.l.).
    double jointedAreniteAffinity = 0.0;
    if (isEnabled(ArchetypeIdentifier::JointedArenitePillarField) && canEvaluateTerrestrial &&
        coarseSiliciclasticMeters >= 18.0 && coarseSiliciclasticMeters >= fineSiliciclasticMeters * 1.15 &&
        lithificationFraction >= 0.45 && brittleDamage > 0.03 && elevationAboveSeaLevelMeters >= 40.0 &&
        elevationAboveSeaLevelMeters < 1'600.0 && temperatureKelvin > 268.0) {
        const double coarseThicknessSignal = evaluateHermiteSmoothStep(18.0, 58.0, coarseSiliciclasticMeters);
        const double coarseDominanceRatio = coarseSiliciclasticMeters / std::max(sedimentThicknessMeters, 1.0e-6);
        const double coarseDominanceSignal = evaluateHermiteSmoothStep(0.48, 0.66, coarseDominanceRatio);
        const double lithificationSignal = evaluateHermiteSmoothStep(0.45, 0.70, lithificationFraction);
        const double tectonicJointingSignal = evaluateHermiteSmoothStep(0.03, 0.09, brittleDamage);
        const double elevationBandSignal =
            evaluateHermiteSmoothStep(40.0, 110.0, elevationAboveSeaLevelMeters) *
            (1.0 - evaluateHermiteSmoothStep(1'300.0, 1'600.0, elevationAboveSeaLevelMeters));
        const double warmSurfaceGate = evaluateHermiteSmoothStep(268.0, 278.0, temperatureKelvin);
        const double lowElevationOrogenShield =
            1.0 - evaluateHermiteSmoothStep(1'100.0, 1'500.0, elevationAboveSeaLevelMeters);
        jointedAreniteAffinity =
            std::clamp(coarseThicknessSignal * coarseDominanceSignal * lithificationSignal * tectonicJointingSignal *
                           elevationBandSignal * warmSurfaceGate * (1.0 - moltenAffinity) * (1.0 - waterAffinity) *
                           (1.0 - 0.85 * orogenicAffinity * (1.0 - lowElevationOrogenShield)),
                       0.0, 1.0);
        stratifiedIncisionAffinity *= (1.0 - jointedAreniteAffinity);
        orogenicAffinity *= (1.0 - jointedAreniteAffinity * lowElevationOrogenShield);
    }

    // Warm humid/active-runoff surface-exposed carbonate karst hillsides (20..1,400 m a.s.l.) forming cascade terraces.
    double carbonateCascadeAffinity = 0.0;
    const double carbonateFraction = sanitizeClampedUnitDouble(worldContext.carbonateFraction);
    const double poreMoistureFraction = sanitizeClampedUnitDouble(worldContext.poreMoistureFraction);
    const double runoffDischarge = sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond);
    const double budykoAridityIndex = sanitizeFiniteDouble(worldContext.budykoAridityIndex, 1.0);
    const double carbonateDominanceRatio = carbonateMeters / std::max(sedimentThicknessMeters, 1.0e-6);
    const bool hasExposedCarbonate =
        (carbonateFraction >= 0.35 && (carbonateMeters >= 12.0 || carbonateFraction >= 0.50)) ||
        (carbonateMeters >= 12.0 && carbonateDominanceRatio >= 0.75);
    const bool hasCarbonateDominance = (sedimentThicknessMeters < 1.0) || (carbonateDominanceRatio >= 0.30);
    const bool hasActiveKarstHydrology =
        (budykoAridityIndex < 1.8) && ((poreMoistureFraction >= 0.12) || (runoffDischarge >= 8.0));
    if (isEnabled(ArchetypeIdentifier::CarbonateCascadeTerrace) && canEvaluateTerrestrial && hasExposedCarbonate &&
        hasCarbonateDominance && hasActiveKarstHydrology && temperatureKelvin >= 273.0 &&
        elevationAboveSeaLevelMeters >= 20.0 && elevationAboveSeaLevelMeters <= 1'400.0) {
        const double exposedCarbonateSignal = std::max(evaluateHermiteSmoothStep(0.35, 0.68, carbonateFraction),
                                                       evaluateHermiteSmoothStep(0.75, 0.90, carbonateDominanceRatio));
        const double thicknessSignal = std::max(evaluateHermiteSmoothStep(12.0, 48.0, carbonateMeters),
                                                evaluateHermiteSmoothStep(0.50, 0.68, carbonateFraction));
        const double carbonateSignal = exposedCarbonateSignal * thicknessSignal;
        const double climateMoistureGate = 1.0 - evaluateHermiteSmoothStep(1.45, 1.80, budykoAridityIndex);
        const double hydrologySignal =
            climateMoistureGate * std::max(evaluateHermiteSmoothStep(0.12, 0.36, poreMoistureFraction),
                                           evaluateHermiteSmoothStep(8.0, 32.0, runoffDischarge));
        const double elevationBandSignal =
            evaluateHermiteSmoothStep(20.0, 85.0, elevationAboveSeaLevelMeters) *
            (1.0 - evaluateHermiteSmoothStep(1'150.0, 1'400.0, elevationAboveSeaLevelMeters));
        const double warmGate = evaluateHermiteSmoothStep(273.0, 279.0, temperatureKelvin);
        const double lowHillsideOrogenShield =
            1.0 - evaluateHermiteSmoothStep(1'000.0, 1'350.0, elevationAboveSeaLevelMeters);
        carbonateCascadeAffinity =
            std::clamp(carbonateSignal * hydrologySignal * elevationBandSignal * warmGate * (1.0 - moltenAffinity) *
                           (1.0 - waterAffinity) * (1.0 - 0.85 * orogenicAffinity * (1.0 - lowHillsideOrogenShield)),
                       0.0, 1.0);
        stratifiedIncisionAffinity *= (1.0 - carbonateCascadeAffinity);
        jointedAreniteAffinity *= (1.0 - carbonateCascadeAffinity);
        orogenicAffinity *= (1.0 - carbonateCascadeAffinity * lowHillsideOrogenShield);
    }

    double glacialAffinity = 0.0;
    const double surfaceIceFraction = sanitizeClampedUnitDouble(worldContext.surfaceIceFraction);
    const double glacialErosionDepthMeters = sanitizeNonNegativeDouble(worldContext.glacialErosionDepthMeters);
    if (isEnabled(ArchetypeIdentifier::GlacialCryosphereTrough) && canEvaluateTerrestrial &&
        temperatureKelvin < 274.5) {
        const double coldGate = 1.0 - evaluateHermiteSmoothStep(264.0, 274.5, temperatureKelvin);
        const double snowMassPerSquareMeter = sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter);
        const double iceSignal = std::max({
            evaluateHermiteSmoothStep(0.12, 0.45, surfaceIceFraction),
            evaluateHermiteSmoothStep(240.0, 900.0, snowMassPerSquareMeter),
            evaluateHermiteSmoothStep(0.40, 4.0, glacialErosionDepthMeters),
        });
        glacialAffinity = std::clamp(coldGate * iceSignal * (1.0 - moltenAffinity) * (1.0 - waterAffinity), 0.0, 1.0);
        orogenicAffinity *= (1.0 - 0.85 * glacialAffinity);
        stratifiedIncisionAffinity *= (1.0 - 0.85 * glacialAffinity);
        jointedAreniteAffinity *= (1.0 - 0.85 * glacialAffinity);
        carbonateCascadeAffinity *= (1.0 - 0.85 * glacialAffinity);
    }

    // Moist temperate/sub-boreal humus-mantled vegetated lowlands and rolling foothills (-250..1,550 m a.s.l.).
    double humusCanopyFloorAffinity = 0.0;
    const double vegetationCarbon = sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter);
    const double soilThicknessMeters = sanitizeNonNegativeDouble(worldContext.soilThicknessMeters);
    if (isEnabled(ArchetypeIdentifier::HumusCanopyFloor) && canEvaluateTerrestrial && temperatureKelvin >= 268.0 &&
        elevationAboveSeaLevelMeters >= -250.0 && elevationAboveSeaLevelMeters <= 1'550.0 && vegetationCarbon >= 0.30 &&
        (soilThicknessMeters >= 0.15 || vegetationCarbon >= 1.5) && budykoAridityIndex < 1.85) {
        const double warmSurfaceSignal = evaluateHermiteSmoothStep(268.0, 278.0, temperatureKelvin);
        const double elevationBandSignal =
            evaluateHermiteSmoothStep(-250.0, -150.0, elevationAboveSeaLevelMeters) *
            (0.65 + 0.35 * evaluateHermiteSmoothStep(-50.0, 40.0, elevationAboveSeaLevelMeters)) *
            (1.0 - evaluateHermiteSmoothStep(1'250.0, 1'550.0, elevationAboveSeaLevelMeters));
        const double vegetationSignal = evaluateHermiteSmoothStep(0.30, 0.95, vegetationCarbon);
        const double substrateSignal = std::max(evaluateHermiteSmoothStep(0.15, 0.55, soilThicknessMeters),
                                                evaluateHermiteSmoothStep(1.5, 4.5, vegetationCarbon));
        const double moistureSignal = 1.0 - evaluateHermiteSmoothStep(1.25, 1.85, budykoAridityIndex);
        const double denseCanopyMantleShield =
            evaluateHermiteSmoothStep(1.2, 2.8, vegetationCarbon) *
            (1.0 - evaluateHermiteSmoothStep(1.25, 1.80, budykoAridityIndex)) *
            (1.0 - evaluateHermiteSmoothStep(950.0, 1'350.0, elevationAboveSeaLevelMeters));
        humusCanopyFloorAffinity =
            std::clamp(warmSurfaceSignal * elevationBandSignal * vegetationSignal * substrateSignal * moistureSignal *
                           (1.0 - moltenAffinity) * (1.0 - waterAffinity) * (1.0 - glacialAffinity) *
                           (1.0 - orogenicAffinity * (1.0 - 0.65 * denseCanopyMantleShield)) *
                           (1.0 - stratifiedIncisionAffinity * (1.0 - denseCanopyMantleShield)) *
                           (1.0 - jointedAreniteAffinity) * (1.0 - carbonateCascadeAffinity),
                       0.0, 1.0);
        stratifiedIncisionAffinity *= (1.0 - humusCanopyFloorAffinity * denseCanopyMantleShield);
        orogenicAffinity *= (1.0 - 0.65 * humusCanopyFloorAffinity * denseCanopyMantleShield);
    }

    // Dry heavily brittle-damaged impact-scarred crust with weak fluvial/glacial/vegetative resurfacing.
    double bolideImpactAffinity = 0.0;
    if (isEnabled(ArchetypeIdentifier::BolideImpactField) && canEvaluateTerrestrial && brittleDamage >= 0.24 &&
        vegetationCarbon < 0.20 && poreMoistureFraction < 0.16 && sedimentThicknessMeters < 24.0 &&
        glacialErosionDepthMeters < 35.0 && surfaceIceFraction < 0.22 && elevationAboveSeaLevelMeters >= -2'000.0 &&
        elevationAboveSeaLevelMeters <= 1'600.0) {
        const double damageSignal = evaluateHermiteSmoothStep(0.24, 0.50, brittleDamage);
        const double barrenSignal = 1.0 - evaluateHermiteSmoothStep(0.05, 0.20, vegetationCarbon);
        const double drynessSignal = 1.0 - evaluateHermiteSmoothStep(0.04, 0.16, poreMoistureFraction);
        const double lowSedimentSignal = 1.0 - evaluateHermiteSmoothStep(8.0, 24.0, sedimentThicknessMeters);
        const double unglaciatedSignal = (1.0 - evaluateHermiteSmoothStep(8.0, 35.0, glacialErosionDepthMeters)) *
                                         (1.0 - evaluateHermiteSmoothStep(0.08, 0.22, surfaceIceFraction));
        const double highlandOrogenShield =
            (1.0 - evaluateHermiteSmoothStep(950.0, 1'450.0, elevationAboveSeaLevelMeters)) *
            (1.0 - evaluateHermiteSmoothStep(35'000.0, 42'000.0, crustalTotalThicknessMeters));
        bolideImpactAffinity = std::clamp(
            damageSignal * barrenSignal * drynessSignal * lowSedimentSignal * unglaciatedSignal *
                (1.0 - moltenAffinity) * (1.0 - waterAffinity) * (1.0 - glacialAffinity) *
                (1.0 - stratifiedIncisionAffinity) * (1.0 - jointedAreniteAffinity) * (1.0 - carbonateCascadeAffinity) *
                (1.0 - humusCanopyFloorAffinity) * (1.0 - 0.85 * orogenicAffinity * (1.0 - highlandOrogenShield)),
            0.0, 1.0);
        orogenicAffinity *= (1.0 - bolideImpactAffinity * highlandOrogenShield);
    }

    const double landCoveredWeight = orogenicAffinity + stratifiedIncisionAffinity + glacialAffinity +
                                     jointedAreniteAffinity + carbonateCascadeAffinity + humusCanopyFloorAffinity +
                                     bolideImpactAffinity;
    if (isSubmergedLiquidWater) {
        const double submergedRemainder = std::max(0.0, 1.0 - std::min(1.0, moltenAffinity + landCoveredWeight));
        waterAffinity = std::clamp(std::max(waterAffinity, subcriticalWaterGate * submergedRemainder), 0.0, 1.0);
    }

    const double coveredWeight = std::clamp(moltenAffinity + waterAffinity + landCoveredWeight, 0.0, 1.0);
    double fallbackAffinity = 1.0 - evaluateHermiteSmoothStep(0.0, 0.02, coveredWeight);
    if (!isEnabled(ArchetypeIdentifier::Fallback) && coveredWeight > 1.0e-6) {
        fallbackAffinity = 0.0;
    }

    return std::array<double, archetypeIdentifierCount>{
        fallbackAffinity,           moltenAffinity,       waterAffinity,          orogenicAffinity,
        stratifiedIncisionAffinity, glacialAffinity,      jointedAreniteAffinity, carbonateCascadeAffinity,
        humusCanopyFloorAffinity,   bolideImpactAffinity,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
