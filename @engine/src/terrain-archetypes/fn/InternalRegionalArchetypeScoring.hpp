// Cohesive regional archetype affinity competition (358 lines): evaluates coupled sea-level-relative and multiscale
// geometric (Regional -> Meso -> Site) affinities across fluid, cryosphere, tectonic, sedimentary, karst, humus,
// impact, and submerged-remainder regimes in one ordered pass while guaranteeing zero-fallback coverage.
#pragma once

#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalElevationAboveSeaLevel.hpp"
#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <array>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline std::array<double, archetypeIdentifierCount> evaluateRegionalArchetypeAffinities(
    const WorldArchetypeContext& worldContext, const multiscaleField::MultiscaleFieldContext& multiscaleContext,
    const ArchetypeDebugSettings& debugSettings) noexcept {
    const double temperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const double liquidFraction = sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction);
    const double waterDepthMeters = sanitizeNonNegativeDouble(worldContext.waterDepthMeters);
    const double elevationAboveSeaLevelMeters = computeElevationAboveSeaLevelMeters(worldContext);
    const double crustalTotalThicknessMeters = sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters);
    const double brittleDamage = sanitizeClampedUnitDouble(worldContext.brittleDamage);
    const double localSlopeGradient = sanitizeNonNegativeDouble(worldContext.localSlopeGradient);

    const double ridgeSpine = sanitizeClampedUnitDouble(multiscaleContext.meso.ridgeSpineFactor);
    const double valleyFloor = sanitizeClampedUnitDouble(multiscaleContext.meso.valleyFloorWeight);
    const double plateauEscarpment = sanitizeClampedUnitDouble(multiscaleContext.meso.plateauEscarpmentWeight);
    const double drainageProximity = sanitizeClampedUnitDouble(multiscaleContext.meso.drainageChannelProximity);
    const double outcropExposure = sanitizeClampedUnitDouble(multiscaleContext.site.outcropExposureWeight);
    const double escarpmentRim = sanitizeClampedUnitDouble(multiscaleContext.site.escarpmentRimWeight);
    const double channelBench = sanitizeClampedUnitDouble(multiscaleContext.site.channelBenchWeight);
    const double beltEnvelope = sanitizeClampedUnitDouble(multiscaleContext.regional.orogenicBeltEnvelope);
    const double watershedConvergence =
        sanitizeClampedUnitDouble(multiscaleContext.regional.watershedConvergenceFactor);
    const double signedMesoReliefMeters = sanitizeFiniteDouble(multiscaleContext.meso.signedMesoReliefMeters, 0.0);

    const double ridgeExposure = std::clamp(0.55 * ridgeSpine + 0.25 * outcropExposure + 0.20 * beltEnvelope, 0.0, 1.0);
    const double escarpmentFocus =
        std::clamp(std::max(0.55 * plateauEscarpment + 0.25 * escarpmentRim + 0.20 * outcropExposure,
                            0.68 * ridgeSpine + 0.32 * outcropExposure),
                   0.0, 1.0);
    const double valleyCorridor = std::clamp(
        0.60 * valleyFloor + 0.24 * drainageProximity + 0.16 * std::max(channelBench, watershedConvergence), 0.0, 1.0);
    const double mountainValleyOpening = evaluateHermiteSmoothStep(0.36, 0.78, valleyCorridor) *
                                         (1.0 - evaluateHermiteSmoothStep(0.24, 0.58, ridgeSpine));
    const double escarpmentConcentration = evaluateHermiteSmoothStep(0.16, 0.42, escarpmentFocus) *
                                           (1.0 - 0.80 * evaluateHermiteSmoothStep(0.46, 0.78, valleyFloor));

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

    const double terrestrialDryGate =
        1.0 - evaluateHermiteSmoothStep(liquidWaterMinimumDepthMeters, liquidWaterFullDepthMeters, waterDepthMeters);
    const bool canEvaluateTerrestrial = terrestrialDryGate > 1.0e-6;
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
        const double rawOrogenic =
            std::max(highSummitSignal, elevationSignal * std::max(crustThicknessSignal, deformationSignal));
        const double ridgeModulatedOrogenic =
            std::clamp(rawOrogenic + 0.12 * ridgeExposure * elevationSignal, 0.0, 1.0);
        orogenicAffinity =
            std::clamp(ridgeModulatedOrogenic * (1.0 - moltenAffinity) * (1.0 - waterAffinity), 0.0, 1.0);
    }

    double stratifiedIncisionAffinity = 0.0;
    if (isEnabled(ArchetypeIdentifier::StratifiedFluvialIncision) && canEvaluateTerrestrial) {
        const double sedimentSignal = evaluateHermiteSmoothStep(18.0, 95.0, sedimentThicknessMeters);
        const double lithificationSignal = evaluateHermiteSmoothStep(0.35, 0.68, lithificationFraction);
        const double plateauElevationSignal =
            evaluateHermiteSmoothStep(-500.0, -350.0, elevationAboveSeaLevelMeters) *
            (0.35 + 0.65 * evaluateHermiteSmoothStep(0.0, 320.0, elevationAboveSeaLevelMeters));
        const double effectiveOrogenElevationMeters =
            elevationAboveSeaLevelMeters - 480.0 * mountainValleyOpening * drainageProximity;
        const double highOrogenSuppression =
            1.0 - 0.85 * evaluateHermiteSmoothStep(1'500.0, 2'300.0, effectiveOrogenElevationMeters);
        const double warmSurfaceGate = evaluateHermiteSmoothStep(268.0, 278.0, temperatureKelvin);
        const double orogenicSuppressionInValley = 0.85 * (1.0 - 0.65 * mountainValleyOpening * drainageProximity);
        stratifiedIncisionAffinity = std::clamp(
            sedimentSignal * lithificationSignal * plateauElevationSignal * highOrogenSuppression * warmSurfaceGate *
                (1.0 - moltenAffinity) * (1.0 - waterAffinity) * (1.0 - orogenicSuppressionInValley * orogenicAffinity),
            0.0, 1.0);
        const double gentlePlateauShield =
            (1.0 - evaluateHermiteSmoothStep(0.10, 0.24, brittleDamage)) *
            (1.0 - evaluateHermiteSmoothStep(1'350.0, 1'750.0, elevationAboveSeaLevelMeters));
        const double valleyIncisionShield =
            std::max(gentlePlateauShield, 0.72 * mountainValleyOpening * drainageProximity);
        orogenicAffinity *= (1.0 - stratifiedIncisionAffinity * valleyIncisionShield);
    }

    const double vegetationCarbon = sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter);
    const double soilThicknessMeters = sanitizeNonNegativeDouble(worldContext.soilThicknessMeters);
    const double budykoAridityIndex = sanitizeFiniteDouble(worldContext.budykoAridityIndex, 1.0);
    // Smooth continuous humus plateau-valley eligibility (replaces hard boolean cutoff across climate/soil gradients).
    const double humusPlateauValleyEligibility =
        (isEnabled(ArchetypeIdentifier::HumusCanopyFloor) && canEvaluateTerrestrial && vegetationCarbon > 0.24 &&
         temperatureKelvin > 268.0 && budykoAridityIndex < 1.90)
            ? std::clamp(evaluateHermiteSmoothStep(268.0, 276.0, temperatureKelvin) *
                             evaluateHermiteSmoothStep(-250.0, -150.0, elevationAboveSeaLevelMeters) *
                             (1.0 - evaluateHermiteSmoothStep(1'300.0, 1'580.0, elevationAboveSeaLevelMeters)) *
                             evaluateHermiteSmoothStep(0.24, 0.72, vegetationCarbon) *
                             std::max(evaluateHermiteSmoothStep(0.12, 0.42, soilThicknessMeters),
                                      evaluateHermiteSmoothStep(1.2, 3.2, vegetationCarbon)) *
                             (1.0 - evaluateHermiteSmoothStep(1.30, 1.90, budykoAridityIndex)),
                         0.0, 1.0)
            : 0.0;

    // Quartz-arenite-dominant lithified sedimentary tablelands with moderate tectonic jointing (< 1,600 m a.s.l.):
    // pillars concentrate along eroded plateau escarpments & fracture rims while broad valleys open to meadow/fluvial.
    double jointedAreniteAffinity = 0.0;
    if (isEnabled(ArchetypeIdentifier::JointedArenitePillarField) && canEvaluateTerrestrial &&
        coarseSiliciclasticMeters > 18.0 && lithificationFraction > 0.45 && brittleDamage > 0.03 &&
        temperatureKelvin > 268.0) {
        const double coarseThicknessSignal = evaluateHermiteSmoothStep(18.0, 58.0, coarseSiliciclasticMeters);
        const double coarseToFineRatio = coarseSiliciclasticMeters / std::max(fineSiliciclasticMeters, 1.0e-6);
        const double coarseOverFineSignal = evaluateHermiteSmoothStep(0.95, 1.35, coarseToFineRatio);
        const double coarseDominanceRatio = coarseSiliciclasticMeters / std::max(sedimentThicknessMeters, 1.0e-6);
        const double coarseDominanceSignal =
            evaluateHermiteSmoothStep(0.46, 0.66, coarseDominanceRatio) * coarseOverFineSignal;
        const double lithificationSignal = evaluateHermiteSmoothStep(0.45, 0.70, lithificationFraction);
        const double tectonicJointingSignal = evaluateHermiteSmoothStep(0.03, 0.09, brittleDamage);
        const double elevationBandSignal =
            evaluateHermiteSmoothStep(40.0, 110.0, elevationAboveSeaLevelMeters) *
            (1.0 - evaluateHermiteSmoothStep(1'300.0, 1'600.0, elevationAboveSeaLevelMeters));
        const double warmSurfaceGate = evaluateHermiteSmoothStep(268.0, 278.0, temperatureKelvin);
        const double lowElevationOrogenShield =
            1.0 - evaluateHermiteSmoothStep(1'100.0, 1'500.0, elevationAboveSeaLevelMeters);
        const double baseJointedAffinity =
            std::clamp(coarseThicknessSignal * coarseDominanceSignal * lithificationSignal * tectonicJointingSignal *
                           elevationBandSignal * warmSurfaceGate * (1.0 - moltenAffinity) * (1.0 - waterAffinity) *
                           (1.0 - 0.85 * orogenicAffinity * (1.0 - lowElevationOrogenShield)),
                       0.0, 1.0);

        const double aridIncisedChannelOpening = (1.0 - humusPlateauValleyEligibility) *
                                                 evaluateHermiteSmoothStep(0.02, 0.14, stratifiedIncisionAffinity) *
                                                 evaluateHermiteSmoothStep(0.44, 0.80, valleyCorridor) *
                                                 evaluateHermiteSmoothStep(0.32, 0.72, drainageProximity) *
                                                 (1.0 - evaluateHermiteSmoothStep(0.28, 0.62, escarpmentFocus));
        // Humid sandstone basins (Budyko < 1.2) blanket broad valleys & flat interiors with woodland humus, leaving
        // jointed pillars strictly along escarpment margins; semi-arid tablelands (Budyko 1.3..1.8) restrict meadow
        // incursion to moisture-converging valley corridors.
        const double humidPlateauMeadowDriver =
            humusPlateauValleyEligibility * ((1.0 - evaluateHermiteSmoothStep(1.10, 1.52, budykoAridityIndex)) +
                                             evaluateHermiteSmoothStep(1.10, 1.52, budykoAridityIndex) *
                                                 evaluateHermiteSmoothStep(0.55, 0.85, valleyCorridor) *
                                                 evaluateHermiteSmoothStep(0.40, 0.78, drainageProximity));
        const double valleyMeadowOpening =
            std::clamp(humidPlateauMeadowDriver * (1.0 - escarpmentConcentration), 0.0, 1.0);
        const double plateauLocalizationFactor = std::clamp(
            1.0 - 0.82 * std::max(valleyMeadowOpening, aridIncisedChannelOpening * stratifiedIncisionAffinity), 0.0,
            1.0);
        jointedAreniteAffinity = std::clamp(baseJointedAffinity * plateauLocalizationFactor, 0.0, 1.0);

        const double fluvialSuppressionByJointed = baseJointedAffinity * (1.0 - 0.90 * aridIncisedChannelOpening);
        stratifiedIncisionAffinity *= (1.0 - fluvialSuppressionByJointed);
        orogenicAffinity *= (1.0 - jointedAreniteAffinity * lowElevationOrogenShield);
    }

    // Warm humid/active-runoff surface-exposed carbonate karst hillsides (20..1,400 m a.s.l.) forming cascade terraces.
    double carbonateCascadeAffinity = 0.0;
    const double carbonateFraction = sanitizeClampedUnitDouble(worldContext.carbonateFraction);
    const double poreMoistureFraction = sanitizeClampedUnitDouble(worldContext.poreMoistureFraction);
    const double runoffDischarge = sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond);
    const double carbonateDominanceRatio = carbonateMeters / std::max(sedimentThicknessMeters, 1.0e-6);
    if (isEnabled(ArchetypeIdentifier::CarbonateCascadeTerrace) && canEvaluateTerrestrial &&
        (carbonateFraction > 0.30 || carbonateDominanceRatio > 0.68) && temperatureKelvin > 273.0 &&
        budykoAridityIndex < 1.85) {
        const double exposedCarbonateSignal = std::max(evaluateHermiteSmoothStep(0.30, 0.65, carbonateFraction),
                                                       evaluateHermiteSmoothStep(0.68, 0.90, carbonateDominanceRatio));
        const double thicknessSignal = std::max(evaluateHermiteSmoothStep(10.0, 48.0, carbonateMeters),
                                                evaluateHermiteSmoothStep(0.46, 0.68, carbonateFraction));
        const double carbonateDominanceGate =
            std::max(1.0 - evaluateHermiteSmoothStep(0.5, 2.5, sedimentThicknessMeters),
                     evaluateHermiteSmoothStep(0.24, 0.42, carbonateDominanceRatio));
        const double carbonateSignal = exposedCarbonateSignal * thicknessSignal * carbonateDominanceGate;
        const double climateMoistureGate = 1.0 - evaluateHermiteSmoothStep(1.40, 1.85, budykoAridityIndex);
        const double hydrologySignal =
            climateMoistureGate * std::max(evaluateHermiteSmoothStep(0.10, 0.36, poreMoistureFraction),
                                           evaluateHermiteSmoothStep(6.0, 32.0, runoffDischarge));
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

    // Moist temperate/sub-boreal humus-mantled lowlands, plateau valleys, and incised mountain valley floors.
    double humusCanopyFloorAffinity = 0.0;
    const double valleyElevationDropMeters = mountainValleyOpening * (720.0 + std::max(0.0, -signedMesoReliefMeters));
    const double effectiveMeadowUpperElevationMeters = elevationAboveSeaLevelMeters - valleyElevationDropMeters;
    if (isEnabled(ArchetypeIdentifier::HumusCanopyFloor) && canEvaluateTerrestrial && vegetationCarbon > 0.30 &&
        temperatureKelvin > 268.0 && budykoAridityIndex < 1.85) {
        const double warmSurfaceSignal = evaluateHermiteSmoothStep(268.0, 278.0, temperatureKelvin);
        const double elevationBandSignal =
            evaluateHermiteSmoothStep(-250.0, -150.0, elevationAboveSeaLevelMeters) *
            (0.65 + 0.35 * evaluateHermiteSmoothStep(-50.0, 40.0, elevationAboveSeaLevelMeters)) *
            (1.0 - evaluateHermiteSmoothStep(1'250.0, 1'550.0, effectiveMeadowUpperElevationMeters));
        const double vegetationSignal = evaluateHermiteSmoothStep(0.30, 0.95, vegetationCarbon);
        const double substrateSignal = std::max(evaluateHermiteSmoothStep(0.15, 0.55, soilThicknessMeters),
                                                evaluateHermiteSmoothStep(1.5, 4.5, vegetationCarbon));
        const double moistureSignal = 1.0 - evaluateHermiteSmoothStep(1.25, 1.85, budykoAridityIndex);
        const double denseCanopyMantleShield =
            evaluateHermiteSmoothStep(1.2, 2.8, vegetationCarbon) *
            (1.0 - evaluateHermiteSmoothStep(1.25, 1.80, budykoAridityIndex)) *
            (1.0 - evaluateHermiteSmoothStep(950.0, 1'350.0, effectiveMeadowUpperElevationMeters));
        const double orogenicSuppressionFactor =
            (1.0 - 0.65 * denseCanopyMantleShield) * (1.0 - 0.90 * mountainValleyOpening);
        const double plateauValleyMeadowShield =
            std::max(denseCanopyMantleShield,
                     0.85 * (1.0 - escarpmentConcentration) * evaluateHermiteSmoothStep(0.28, 0.68, valleyCorridor));
        const double humidJointedSuppression = 1.0 - (1.0 - evaluateHermiteSmoothStep(1.10, 1.52, budykoAridityIndex)) *
                                                         (1.0 - evaluateHermiteSmoothStep(0.16, 0.42, escarpmentFocus));
        const double jointedSuppressionFactor =
            std::clamp(humidJointedSuppression * (1.0 - 0.80 * evaluateHermiteSmoothStep(0.55, 0.85, valleyCorridor) *
                                                            evaluateHermiteSmoothStep(0.40, 0.78, drainageProximity)),
                       0.0, 1.0);
        humusCanopyFloorAffinity =
            std::clamp(warmSurfaceSignal * elevationBandSignal * vegetationSignal * substrateSignal * moistureSignal *
                           (1.0 - moltenAffinity) * (1.0 - waterAffinity) * (1.0 - glacialAffinity) *
                           (1.0 - orogenicAffinity * orogenicSuppressionFactor) *
                           (1.0 - stratifiedIncisionAffinity * (1.0 - plateauValleyMeadowShield)) *
                           (1.0 - jointedAreniteAffinity * jointedSuppressionFactor) * (1.0 - carbonateCascadeAffinity),
                       0.0, 1.0);
        stratifiedIncisionAffinity *= (1.0 - humusCanopyFloorAffinity * plateauValleyMeadowShield);
        jointedAreniteAffinity *= (1.0 - 0.85 * humusCanopyFloorAffinity * (1.0 - escarpmentConcentration) *
                                             std::max(1.0 - evaluateHermiteSmoothStep(1.10, 1.52, budykoAridityIndex),
                                                      evaluateHermiteSmoothStep(0.55, 0.85, valleyCorridor) *
                                                          evaluateHermiteSmoothStep(0.40, 0.78, drainageProximity)));
        orogenicAffinity *=
            (1.0 - humusCanopyFloorAffinity * std::max(0.65 * denseCanopyMantleShield, 0.88 * mountainValleyOpening));
    }

    // Dry heavily brittle-damaged impact-scarred crust with weak fluvial/glacial/vegetative resurfacing.
    double bolideImpactAffinity = 0.0;
    if (isEnabled(ArchetypeIdentifier::BolideImpactField) && canEvaluateTerrestrial && brittleDamage > 0.24 &&
        vegetationCarbon < 0.20 && poreMoistureFraction < 0.16 && sedimentThicknessMeters < 24.0) {
        const double damageSignal = evaluateHermiteSmoothStep(0.24, 0.50, brittleDamage);
        const double barrenSignal = 1.0 - evaluateHermiteSmoothStep(0.05, 0.20, vegetationCarbon);
        const double drynessSignal = 1.0 - evaluateHermiteSmoothStep(0.04, 0.16, poreMoistureFraction);
        const double lowSedimentSignal = 1.0 - evaluateHermiteSmoothStep(8.0, 24.0, sedimentThicknessMeters);
        const double unglaciatedSignal = (1.0 - evaluateHermiteSmoothStep(8.0, 35.0, glacialErosionDepthMeters)) *
                                         (1.0 - evaluateHermiteSmoothStep(0.08, 0.22, surfaceIceFraction));
        const double elevationBandSignal =
            evaluateHermiteSmoothStep(-2'200.0, -1'750.0, elevationAboveSeaLevelMeters) *
            (1.0 - evaluateHermiteSmoothStep(1'350.0, 1'680.0, elevationAboveSeaLevelMeters));
        const double highlandOrogenShield =
            (1.0 - evaluateHermiteSmoothStep(950.0, 1'450.0, elevationAboveSeaLevelMeters)) *
            (1.0 - evaluateHermiteSmoothStep(35'000.0, 42'000.0, crustalTotalThicknessMeters));
        bolideImpactAffinity = std::clamp(
            damageSignal * barrenSignal * drynessSignal * lowSedimentSignal * unglaciatedSignal * elevationBandSignal *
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

[[nodiscard]] inline std::array<double, archetypeIdentifierCount> evaluateRegionalArchetypeAffinities(
    const WorldArchetypeContext& worldContext, const ArchetypeDebugSettings& debugSettings) noexcept {
    const multiscaleField::MultiscaleFieldContext multiscaleContext =
        evaluateWorldArchetypeMultiscaleField(worldContext);
    return evaluateRegionalArchetypeAffinities(worldContext, multiscaleContext, debugSettings);
}

} // namespace derivean::engine::terrainArchetypes::detail
