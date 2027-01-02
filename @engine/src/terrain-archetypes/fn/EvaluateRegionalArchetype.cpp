#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"

#include "branchless-math/fn/BranchlessClassification.hpp"
#include "multiscale-field/fn/BuildPlanetaryTruthSample.hpp"
#include "multiscale-field/fn/EvaluateMultiscaleFieldContext.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalRegionalArchetypeScoring.hpp"
#include "terrain-archetypes/fn/InternalRegionalTransitionSharpening.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <array>
#include <cmath>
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
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.seaLevelReferenceMeters);
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.solidSeabedElevationMeters);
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
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.extrusiveEdificeThicknessMeters);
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
    structuralHash = detail::combineSignatureHashDouble(structuralHash, worldContext.lithosphereFabricStrength);
    structuralHash = detail::combineSignatureHashDouble(
        structuralHash, worldContext.prevailingWindWorldVectorMetersPerSecond.coordinateX);
    structuralHash = detail::combineSignatureHashDouble(
        structuralHash, worldContext.prevailingWindWorldVectorMetersPerSecond.coordinateY);
    structuralHash = detail::combineSignatureHashDouble(
        structuralHash, worldContext.prevailingWindWorldVectorMetersPerSecond.coordinateZ);
    const bool hasActiveOverride =
        worldContext.hasGeologicalStackRecipeOverride && worldContext.geologicalStackRecipeOverride != nullptr;
    structuralHash = detail::combineSignatureHashWord(structuralHash, hasActiveOverride ? 1ULL : 0ULL);
    if (hasActiveOverride) {
        const GeologicalStackRecipe& overrideRecipe = *worldContext.geologicalStackRecipeOverride;
        structuralHash = detail::combineSignatureHashDouble(structuralHash, overrideRecipe.beddingTiltDegrees);
        structuralHash = detail::combineSignatureHashDouble(structuralHash, overrideRecipe.foldAmplitudeMeters);
        structuralHash = detail::combineSignatureHashDouble(structuralHash, overrideRecipe.faultThrowMeters);
        structuralHash = detail::combineSignatureHashDouble(structuralHash, overrideRecipe.softLayerRecessDepthMeters);
        structuralHash = detail::combineSignatureHashDouble(structuralHash, overrideRecipe.hardLedgeProtrusionMeters);
        structuralHash = detail::combineSignatureHashDouble(structuralHash, overrideRecipe.fractureApertureMeters);
        structuralHash =
            detail::combineSignatureHashDouble(structuralHash, overrideRecipe.basalArchApertureHeightMeters);
        structuralHash =
            detail::combineSignatureHashDouble(structuralHash, overrideRecipe.precipitateTerraceLipOverhangMeters);
        structuralHash =
            detail::combineSignatureHashDouble(structuralHash, overrideRecipe.cryosphereIceMantleThicknessMeters);
        structuralHash = detail::combineSignatureHashWord(
            structuralHash, static_cast<std::uint64_t>(overrideRecipe.conjugateJointSetCount));
    }

    std::uint64_t surficialHash =
        detail::combineSignatureHashDouble(surficialDomainSeed, worldContext.surfaceTemperatureKelvin);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.surfaceLiquidFraction);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.waterDepthMeters);
    surficialHash =
        detail::combineSignatureHashDouble(surficialHash, worldContext.waterSurfaceReferenceElevationMeters);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.surfaceIceFraction);
    surficialHash = detail::combineSignatureHashDouble(surficialHash, worldContext.seaIceFreeboardDeltaMeters);
    surficialHash = detail::combineSignatureHashFloat(surficialHash, worldContext.seaIceBlendWeight);
    surficialHash = detail::combineSignatureHashFloat(surficialHash, worldContext.oceanSignificantWaveHeightMeters);
    surficialHash = detail::combineSignatureHashFloat(surficialHash, worldContext.oceanPeakWavePeriodSeconds);
    surficialHash =
        detail::combineSignatureHashDouble(surficialHash, worldContext.oceanDominantWaveDirectionUnit.coordinateX);
    surficialHash =
        detail::combineSignatureHashDouble(surficialHash, worldContext.oceanDominantWaveDirectionUnit.coordinateY);
    surficialHash =
        detail::combineSignatureHashDouble(surficialHash, worldContext.oceanDominantWaveDirectionUnit.coordinateZ);
    surficialHash = detail::combineSignatureHashWord(surficialHash, worldContext.hasWater ? 1ULL : 0ULL);
    surficialHash = detail::combineSignatureHashWord(surficialHash, worldContext.hasNearbyWaterSurface ? 1ULL : 0ULL);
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

multiscaleField::MultiscaleFieldContext evaluateWorldArchetypeMultiscaleField(
    const WorldArchetypeContext& worldContext) noexcept {
    const core::Vector3Double unitDirection = detail::sanitizeUnitDirectionVector(worldContext.unitDirection);
    const double resolvedPlanetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const core::Vector3Double surfacePointMeters = core::scaleVector(unitDirection, resolvedPlanetRadiusMeters);
    const multiscaleField::PlanetaryTruthSample truthSample =
        multiscaleField::buildPlanetaryTruthSampleFromWorldContext(worldContext);
    return multiscaleField::evaluateMultiscaleFieldContext(truthSample, surfacePointMeters, worldContext.planetSeed);
}

RegionalArchetypeWeights evaluateRegionalArchetype(const WorldArchetypeContext& worldContext,
                                                   const multiscaleField::MultiscaleFieldContext& multiscaleContext,
                                                   const ArchetypeDebugSettings& debugSettings,
                                                   bool includeRevisionSignature) noexcept {
    RegionalArchetypeWeights result{};
    if (includeRevisionSignature) {
        result.revisionSignature = computeArchetypeTileRevisionSignature(worldContext);
    }
    result.weights.fill(0.0f);
    result.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)] = 1.0f;
    result.primaryIdentifier = ArchetypeIdentifier::Fallback;
    result.isFallback = true;

    if (debugSettings.forceFallbackMode || !debugSettings.enableWorldLayer || !debugSettings.enableRegionalLayer) {
        return result;
    }

    const std::array<double, archetypeIdentifierCount> affinities =
        detail::evaluateRegionalArchetypeAffinities(worldContext, multiscaleContext, debugSettings);
    const std::array<double, archetypeIdentifierCount> sharpenedWeights =
        detail::sharpenRegionalArchetypeWeights(affinities, worldContext, multiscaleContext);
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        const std::size_t slotIndex = archetypeIdentifierIndex(identifier);
        result.weights[slotIndex] = static_cast<float>(sharpenedWeights[slotIndex]);
    }

    std::uint8_t bestIdentifierByte = static_cast<std::uint8_t>(ArchetypeIdentifier::Fallback);
    float bestWeight = result.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)];
    for (const ArchetypeIdentifier candidate : orderedArchetypeIdentifiers) {
        const float candidateWeight = result.weights[archetypeIdentifierIndex(candidate)];
        branchlessMath::updateMaximumCandidateBranchlessUint8Float(static_cast<std::uint8_t>(candidate),
                                                                   candidateWeight, bestIdentifierByte, bestWeight);
    }
    const auto bestIdentifier = static_cast<ArchetypeIdentifier>(bestIdentifierByte);

    result.primaryIdentifier = bestIdentifier;
    result.isFallback = (bestIdentifier == ArchetypeIdentifier::Fallback);
    return result;
}

RegionalArchetypeWeights evaluateRegionalArchetype(const WorldArchetypeContext& worldContext,
                                                   const ArchetypeDebugSettings& debugSettings,
                                                   bool includeRevisionSignature) noexcept {
    const multiscaleField::MultiscaleFieldContext multiscaleContext =
        evaluateWorldArchetypeMultiscaleField(worldContext);
    return evaluateRegionalArchetype(worldContext, multiscaleContext, debugSettings, includeRevisionSignature);
}

} // namespace derivean::engine::terrainArchetypes
