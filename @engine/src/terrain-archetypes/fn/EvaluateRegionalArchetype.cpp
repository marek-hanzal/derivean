#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes {

ArchetypeTileRevisionSignature computeArchetypeTileRevisionSignature(
    const WorldArchetypeContext& worldContext) noexcept {
    constexpr std::uint64_t structuralDomainSeed = 0x5354525543545552ULL;
    constexpr std::uint64_t surficialDomainSeed = 0x5355524649434941ULL;

    std::uint64_t structuralHash = detail::combineSignatureHashWord(structuralDomainSeed, worldContext.planetSeed);
    structuralHash =
        detail::combineSignatureHashWord(structuralHash, static_cast<std::uint64_t>(worldContext.columnIndex));
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.planetRadiusMeters);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.unitDirection.coordinateX);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.unitDirection.coordinateY);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.unitDirection.coordinateZ);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.elevationMeters);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.lithosphereThicknessMeters);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.crustalTotalThicknessMeters);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.soilThicknessMeters);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.basaltFraction);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.felsicFraction);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.carbonateFraction);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.biogenicCarbonateFraction);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.brittleDamage);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.strainRatePerSecond);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.localSlopeGradient);
    structuralHash =
        detail::combineSignatureHashDouble(structuralHash, worldContext.coarseSiliciclasticThicknessMeters);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.fineSiliciclasticThicknessMeters);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.carbonateThicknessMeters);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.evaporiteThicknessMeters);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.sedimentLithificationFraction);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.glacialErosionDepthMeters);
    structuralHash =
        detail::combineSignatureHashDouble(structuralHash, worldContext.vegetationCarbonKilogramsPerSquareMeter);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.volcanicEdificeThicknessMeters);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.signedConvergencePerSecond);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.budykoAridityIndex);
    structuralHash =
        detail::combineSignatureHashDouble(structuralHash, worldContext.runoffDischargeCubicMetersPerSecond);
    structuralHash =
        detail::combineSignatureHashDouble(structuralHash, worldContext.tectonicStrikeWorldUnit.coordinateX);
    structuralHash =
        detail::combineSignatureHashDouble(structuralHash, worldContext.tectonicStrikeWorldUnit.coordinateY);
    structuralHash =
        detail::combineSignatureHashDouble(structuralHash, worldContext.tectonicStrikeWorldUnit.coordinateZ);

    std::uint64_t surficialHash =
        detail::combineSignatureHashDouble(surficialDomainSeed, worldContext.surfaceTemperatureKelvin);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.surfaceLiquidFraction);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.waterDepthMeters);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.surfaceIceFraction);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.seaIceFreeboardDeltaMeters);
    surficialHash = detail::combineSignatureHashFloat(surficialHash, worldContext.oceanSignificantWaveHeightMeters);
    surficialHash = detail::combineSignatureHashFloat(surficialHash, worldContext.oceanPeakWavePeriodSeconds);
    surficialHash = detail::combineSignatureHashWord(surficialHash, worldContext.hasWater ? 1ULL : 0ULL);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.snowMassKilogramsPerSquareMeter);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.poreMoistureFraction);
    surficialHash =
        detail::combineSignatureHashDouble(surficialHash, worldContext.livePrecipitationRateMetersPerSecond);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.liveDepositedThicknessMeters);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.liveThermalFluxWattsPerSquareMeter);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.liveFlowVelocityMetersPerSecond);
    surficialHash =
        detail::combineSignatureHashWord(surficialHash, worldContext.hasLiveDepositedMaterialOverride ? 1ULL : 0ULL);
    if (worldContext.hasLiveDepositedMaterialOverride) {
        surficialHash = detail::combineSignatureHashFloat(surficialHash, worldContext.liveDepositedLinearAlbedoRgb.r);
        surficialHash = detail::combineSignatureHashFloat(surficialHash, worldContext.liveDepositedLinearAlbedoRgb.g);
        surficialHash = detail::combineSignatureHashFloat(surficialHash, worldContext.liveDepositedLinearAlbedoRgb.b);
        surficialHash = detail::combineSignatureHashFloat(surficialHash, worldContext.liveDepositedRoughness);
    }

    return ArchetypeTileRevisionSignature{
        .structuralSignature = structuralHash,
        .surficialStateSignature = surficialHash,
    };
}

RegionalArchetypeWeights evaluateRegionalArchetype(const WorldArchetypeContext& worldContext,
                                                   const ArchetypeDebugSettings& debugSettings) noexcept {
    RegionalArchetypeWeights result{};
    result.revisionSignature = computeArchetypeTileRevisionSignature(worldContext);
    result.weights = {1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    result.primaryIdentifier = ArchetypeIdentifier::Fallback;
    result.isFallback = true;

    if (debugSettings.forceFallbackMode || !debugSettings.enableWorldLayer || !debugSettings.enableRegionalLayer) {
        return result;
    }

    const double temperatureKelvin =
        detail::sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const double liquidFraction = detail::sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction);
    const double waterDepthMeters = detail::sanitizeNonNegativeDouble(worldContext.waterDepthMeters);
    const double elevationMeters = detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double crustalTotalThicknessMeters =
        detail::sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters);
    const double brittleDamage = detail::sanitizeClampedUnitDouble(worldContext.brittleDamage);
    const double localSlopeGradient = detail::sanitizeNonNegativeDouble(worldContext.localSlopeGradient);

    double moltenAffinity = 0.0;
    if (isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::MoltenSilicateOcean) &&
        temperatureKelvin >= minimumMoltenSurfaceTemperatureKelvin) {
        const double temperatureGate = detail::evaluateHermiteSmoothStep(
            minimumMoltenSurfaceTemperatureKelvin,
            minimumMoltenSurfaceTemperatureKelvin + moltenTemperatureGateSpanKelvin, temperatureKelvin);
        const double meltSignal = detail::evaluateHermiteSmoothStep(moltenSilicateMinimumLiquidFraction,
                                                                    moltenSilicateFullLiquidFraction, liquidFraction);
        const double superSolidusSignal = detail::evaluateHermiteSmoothStep(
            silicateSolidusTemperatureKelvin, silicateLiquidusTemperatureKelvin, temperatureKelvin);
        moltenAffinity = std::clamp(temperatureGate * std::max(meltSignal, superSolidusSignal), 0.0, 1.0);
    }

    double waterAffinity = 0.0;
    if (isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::LiquidWaterOcean) &&
        waterDepthMeters >= liquidWaterMinimumDepthMeters && temperatureKelvin < liquidWaterSupercriticalCutoffKelvin) {
        const double depthSignal = detail::evaluateHermiteSmoothStep(liquidWaterMinimumDepthMeters,
                                                                     liquidWaterFullDepthMeters, waterDepthMeters);
        const double subcriticalGate =
            1.0 - detail::evaluateHermiteSmoothStep(liquidWaterSupercriticalCutoffKelvin -
                                                        liquidWaterSupercriticalTransitionSpanKelvin,
                                                    liquidWaterSupercriticalCutoffKelvin, temperatureKelvin);
        waterAffinity = std::clamp(depthSignal * subcriticalGate * (1.0 - moltenAffinity), 0.0, 1.0);
    }

    const double sedimentThicknessMeters =
        detail::sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters) +
        detail::sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters) +
        detail::sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
    const double lithificationFraction =
        detail::sanitizeClampedUnitDouble(worldContext.sedimentLithificationFraction);

    double orogenicAffinity = 0.0;
    if (isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::OrogenicFoldBelt) &&
        waterDepthMeters < liquidWaterMinimumDepthMeters) {
        const double elevationSignal = detail::evaluateHermiteSmoothStep(550.0, 1'400.0, elevationMeters);
        const double highSummitSignal = detail::evaluateHermiteSmoothStep(1'250.0, 2'200.0, elevationMeters);
        const double crustThicknessSignal =
            detail::evaluateHermiteSmoothStep(36'500.0, 45'000.0, crustalTotalThicknessMeters);
        const double deformationSignal = std::max(detail::evaluateHermiteSmoothStep(0.08, 0.35, brittleDamage),
                                                  detail::evaluateHermiteSmoothStep(0.015, 0.045, localSlopeGradient));
        orogenicAffinity =
            std::clamp(std::max(highSummitSignal, elevationSignal * std::max(crustThicknessSignal, deformationSignal)) *
                           (1.0 - moltenAffinity) * (1.0 - waterAffinity),
                       0.0, 1.0);
    }

    double stratifiedIncisionAffinity = 0.0;
    if (isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::StratifiedFluvialIncision) &&
        waterDepthMeters < liquidWaterMinimumDepthMeters && sedimentThicknessMeters > 18.0 &&
        lithificationFraction > 0.35 && elevationMeters > 100.0 && temperatureKelvin > 268.0) {
        const double sedimentSignal = detail::evaluateHermiteSmoothStep(18.0, 95.0, sedimentThicknessMeters);
        const double lithificationSignal = detail::evaluateHermiteSmoothStep(0.35, 0.68, lithificationFraction);
        const double plateauElevationSignal = detail::evaluateHermiteSmoothStep(100.0, 420.0, elevationMeters);
        const double highOrogenSuppression =
            1.0 - 0.85 * detail::evaluateHermiteSmoothStep(1'500.0, 2'300.0, elevationMeters);
        const double warmSurfaceGate = detail::evaluateHermiteSmoothStep(268.0, 278.0, temperatureKelvin);
        stratifiedIncisionAffinity =
            std::clamp(sedimentSignal * lithificationSignal * plateauElevationSignal * highOrogenSuppression *
                           warmSurfaceGate * (1.0 - moltenAffinity) * (1.0 - waterAffinity) *
                           (1.0 - 0.85 * orogenicAffinity),
                       0.0, 1.0);
        // Suppress residual low-deformation orogenic overlap on flat lithified sedimentary plateaus below 1,500 m.
        const double gentlePlateauShield =
            (1.0 - detail::evaluateHermiteSmoothStep(0.10, 0.24, brittleDamage)) *
            (1.0 - detail::evaluateHermiteSmoothStep(1'350.0, 1'750.0, elevationMeters));
        orogenicAffinity *= (1.0 - stratifiedIncisionAffinity * gentlePlateauShield);
    }

    double glacialAffinity = 0.0;
    if (isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::GlacialCryosphereTrough) &&
        waterDepthMeters < liquidWaterMinimumDepthMeters && temperatureKelvin < 273.5) {
        const double coldGate = 1.0 - detail::evaluateHermiteSmoothStep(264.0, 273.5, temperatureKelvin);
        const double surfaceIceFraction = detail::sanitizeClampedUnitDouble(worldContext.surfaceIceFraction);
        const double snowMassPerSquareMeter =
            detail::sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter);
        const double glacialErosionDepthMeters =
            detail::sanitizeNonNegativeDouble(worldContext.glacialErosionDepthMeters);
        const double iceSignal = std::max({
            detail::evaluateHermiteSmoothStep(0.12, 0.45, surfaceIceFraction),
            detail::evaluateHermiteSmoothStep(240.0, 900.0, snowMassPerSquareMeter),
            detail::evaluateHermiteSmoothStep(0.40, 4.0, glacialErosionDepthMeters),
        });
        glacialAffinity = std::clamp(coldGate * iceSignal * (1.0 - moltenAffinity) * (1.0 - waterAffinity), 0.0, 1.0);
        orogenicAffinity *= (1.0 - 0.85 * glacialAffinity);
        stratifiedIncisionAffinity *= (1.0 - 0.85 * glacialAffinity);
    }

    const double coveredWeight = std::clamp(
        moltenAffinity + waterAffinity + orogenicAffinity + stratifiedIncisionAffinity + glacialAffinity, 0.0, 1.0);
    double fallbackAffinity = 1.0 - coveredWeight;
    if (!isArchetypeEnabledInDebugSettings(debugSettings, ArchetypeIdentifier::Fallback) && coveredWeight > 1.0e-6) {
        fallbackAffinity = 0.0;
    }

    const double totalAffinity = fallbackAffinity + moltenAffinity + waterAffinity + orogenicAffinity +
                                 stratifiedIncisionAffinity + glacialAffinity;
    if (!(totalAffinity > 1.0e-6)) {
        return result;
    }

    const double inverseTotal = 1.0 / totalAffinity;
    result.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)] =
        static_cast<float>(fallbackAffinity * inverseTotal);
    result.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)] =
        static_cast<float>(moltenAffinity * inverseTotal);
    result.weights[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)] =
        static_cast<float>(waterAffinity * inverseTotal);
    result.weights[archetypeIdentifierIndex(ArchetypeIdentifier::OrogenicFoldBelt)] =
        static_cast<float>(orogenicAffinity * inverseTotal);
    result.weights[archetypeIdentifierIndex(ArchetypeIdentifier::StratifiedFluvialIncision)] =
        static_cast<float>(stratifiedIncisionAffinity * inverseTotal);
    result.weights[archetypeIdentifierIndex(ArchetypeIdentifier::GlacialCryosphereTrough)] =
        static_cast<float>(glacialAffinity * inverseTotal);

    ArchetypeIdentifier bestIdentifier = ArchetypeIdentifier::Fallback;
    float bestWeight = result.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)];
    for (const ArchetypeIdentifier candidate : orderedArchetypeIdentifiers) {
        const float candidateWeight = result.weights[archetypeIdentifierIndex(candidate)];
        if (candidateWeight > bestWeight) {
            bestWeight = candidateWeight;
            bestIdentifier = candidate;
        }
    }

    result.primaryIdentifier = bestIdentifier;
    result.isFallback = (bestIdentifier == ArchetypeIdentifier::Fallback);
    return result;
}

} // namespace derivean::engine::terrainArchetypes
