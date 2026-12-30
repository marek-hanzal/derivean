#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/RegionalArchetypeCompositionTable.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
#include "terrain-archetypes/fn/InternalBolideTileCraterCache.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionOverhangs.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes {

ArchetypeThreeDimensionalColumnCache prepareArchetypeThreeDimensionalColumnCache(
    const core::Vector3Double& surfaceDirectionUnit, double macroSurfaceElevationMeters,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters, bool populateMatterParameters,
    const PreparedBolideTileCraterList* preparedBolideCraters) noexcept {
    ArchetypeThreeDimensionalColumnCache cache{
        .primaryIdentifier = regionalWeights.primaryIdentifier,
        .initialized = true,
        .baseElevationMeters = detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0),
        .horizontalFilterWidthMeters = detail::sanitizeNonNegativeDouble(horizontalFilterWidthMeters),
        .unitDirection = detail::sanitizeUnitDirectionVector(surfaceDirectionUnit),
        .planetSeed = worldContext.planetSeed,
        .preparedBolideCraters = preparedBolideCraters,
    };
    if (regionalWeights.isFallback) {
        return cache;
    }
    const double nearFieldGate = detail::evaluateThreeDimensionalFilterGate(cache.horizontalFilterWidthMeters);
    cache.primaryWeight =
        nearFieldGate * static_cast<double>(regionalWeights.weights[archetypeIdentifierIndex(cache.primaryIdentifier)]);
    if (!(cache.primaryWeight > 1.0e-5)) {
        return cache;
    }
    const RegionalArchetypeComposition& composition = lookupRegionalArchetypeComposition(cache.primaryIdentifier);
    if (!composition.isLandVolumeStackArchetype) {
        return cache;
    }
    cache.primaryNyquistWeight =
        composition.threeDimensionalNyquistWavelengthMeters > 0.0
            ? detail::evaluateWavelengthNyquistWeight(composition.threeDimensionalNyquistWavelengthMeters,
                                                      cache.horizontalFilterWidthMeters)
            : (1.0 - detail::evaluateHermiteSmoothStep(1.2, 5.5, cache.horizontalFilterWidthMeters));
    if (composition.threeDimensionalSecondaryNyquistWavelengthMeters > 0.0) {
        cache.secondaryNyquistWeight = detail::evaluateWavelengthNyquistWeight(
            composition.threeDimensionalSecondaryNyquistWavelengthMeters, cache.horizontalFilterWidthMeters);
    }
    cache.surfaceWindowInnerMeters = composition.threeDimensionalSurfaceWindowInnerMeters;
    cache.surfaceWindowOuterMeters = composition.threeDimensionalSurfaceWindowOuterMeters;
    if (!(cache.primaryNyquistWeight > 1.0e-4) && cache.primaryIdentifier != ArchetypeIdentifier::OrogenicFoldBelt &&
        cache.primaryIdentifier != ArchetypeIdentifier::StratifiedFluvialIncision) {
        return cache;
    }

    switch (cache.primaryIdentifier) {
    case ArchetypeIdentifier::OrogenicFoldBelt: {
        cache.gateOne = detail::evaluateHermiteSmoothStep(
            cache.baseElevationMeters - 40.0, cache.baseElevationMeters + 220.0, macroSurfaceElevationMeters);
        cache.maximumDeltaBoundMeters = composition.threeDimensionalCachedClampMeters * cache.primaryWeight *
                                        cache.primaryNyquistWeight * cache.gateOne;
        cache.hasActiveThreeDimensionalDetail = cache.primaryNyquistWeight > 1.0e-4 && cache.gateOne > 1.0e-4;
        if (populateMatterParameters) {
            const auto& frames = detail::buildGlobalIcosahedralAxisFrames(cache.planetSeed);
            const auto axisWeights =
                detail::computeOrogenicAxisWeights(cache.unitDirection, worldContext.tectonicStrikeWorldUnit, frames);
            const auto pointSample = detail::evaluateOrogenicReliefPoint(
                cache.unitDirection, worldContext, cache.horizontalFilterWidthMeters, frames, axisWeights);
            cache.matterFieldOne = pointSample.talusApronWeight;
            cache.matterFieldTwo = pointSample.cirqueBowlWeight;
            cache.matterFieldThree = pointSample.foliationPhase;
            cache.matterFieldFour = pointSample.couloirConcavity;
            cache.matterFieldFive = pointSample.buttressExposure;
            cache.matterFieldSix = pointSample.structuralBenchMask;
            cache.hasCachedMatterParameters = true;
        }
        return cache;
    }
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        const double totalDepthMeters = 585.0 * detail::computeStratifiedIncisionVigor(worldContext);
        cache.referenceElevationOneMeters = cache.baseElevationMeters + totalDepthMeters;
        cache.scaleOne = 585.0 / std::max(totalDepthMeters, 1.0);
        const double planetRadius = detail::resolveSafePlanetRadiusMeters(worldContext);
        const core::Vector3Double worldMeters =
            core::scaleVector(cache.unitDirection, planetRadius + macroSurfaceElevationMeters);
        cache.referenceElevationTwoMeters =
            detail::evaluateStratifiedBeddingDipOffsetMeters(worldMeters, cache.planetSeed);
        const double macroDepth =
            (cache.referenceElevationOneMeters + cache.referenceElevationTwoMeters - macroSurfaceElevationMeters) *
            cache.scaleOne;
        if (macroDepth >= 8.0 && macroDepth <= 560.0) {
            const double rimGate = detail::evaluateHermiteSmoothStep(8.0, 22.0, macroDepth);
            const double floorGate = 1.0 - detail::evaluateHermiteSmoothStep(530.0, 560.0, macroDepth);
            const double shaleSoft = 1.0 - 0.78 * detail::evaluateHermiteSmoothStep(352.0, 375.0, macroDepth) *
                                               (1.0 - detail::evaluateHermiteSmoothStep(420.0, 444.0, macroDepth));
            cache.gateOne = rimGate * floorGate * shaleSoft;
        }
        cache.maximumDeltaBoundMeters = composition.threeDimensionalCachedClampMeters * cache.primaryWeight *
                                        cache.primaryNyquistWeight * cache.gateOne;
        cache.hasActiveThreeDimensionalDetail = cache.primaryNyquistWeight > 1.0e-4 && cache.gateOne > 1.0e-4;
        return cache;
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(cache.planetSeed ^ 0x474C414349414C31ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(cache.planetSeed ^ 0x474C414349414C32ULL);
        const auto point = detail::evaluateGlacialCryospherePoint(cache.unitDirection, worldContext,
                                                                  cache.horizontalFilterWidthMeters, basis, frames);
        cache.gateOne = detail::evaluateHermiteSmoothStep(0.10, 0.42, point.crevasseDepthFraction);
        cache.gateTwo = detail::evaluateHermiteSmoothStep(0.28, 0.68, point.nunatakExposure);
        cache.maximumDeltaBoundMeters =
            composition.threeDimensionalCachedClampMeters * cache.primaryWeight * cache.primaryNyquistWeight;
        cache.hasActiveThreeDimensionalDetail = cache.gateOne > 1.0e-4 || cache.gateTwo > 1.0e-4;
        return cache;
    }
    case ArchetypeIdentifier::JointedArenitePillarField: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(cache.planetSeed ^ 0x4152454E49544531ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(cache.planetSeed ^ 0x4152454E49544532ULL);
        const auto point = detail::evaluateJointedArenitePoint(cache.unitDirection, worldContext,
                                                               cache.horizontalFilterWidthMeters, basis, frames);
        cache.referenceElevationOneMeters = cache.baseElevationMeters + point.chasmFloorElevationOffsetMeters;
        const double floorGate = detail::evaluateHermiteSmoothStep(
            9.0, 18.0, macroSurfaceElevationMeters - cache.referenceElevationOneMeters);
        cache.gateOne = floorGate * (1.0 - 0.90 * point.pillarSummitMask);
        cache.maximumDeltaBoundMeters = composition.threeDimensionalCachedClampMeters * cache.primaryWeight *
                                        cache.primaryNyquistWeight * cache.gateOne;
        cache.hasActiveThreeDimensionalDetail = cache.gateOne > 1.0e-4;
        return cache;
    }
    case ArchetypeIdentifier::CarbonateCascadeTerrace: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(cache.planetSeed ^ 0x4341534341444531ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(cache.planetSeed ^ 0x4341534341444532ULL);
        const auto point = detail::evaluateCarbonateCascadePoint(cache.unitDirection, worldContext,
                                                                 cache.horizontalFilterWidthMeters, basis, frames);
        const double poolProtection = 1.0 - detail::evaluateHermiteSmoothStep(0.05, 0.30, point.poolWaterMask);
        const double spillwaySmoothingScale = 1.0 - 0.72 * std::clamp(point.spillwayWaterfallMask, 0.0, 1.0);
        cache.gateOne = detail::evaluateHermiteSmoothStep(0.18, 0.72, point.damCurtainWallMask) *
                        point.corridorInteriorMask * poolProtection * spillwaySmoothingScale;
        cache.referenceElevationOneMeters = cache.baseElevationMeters + point.rimstoneLipElevationOffsetMeters;
        cache.maximumDeltaBoundMeters = composition.threeDimensionalCachedClampMeters * cache.primaryWeight *
                                        cache.primaryNyquistWeight * cache.gateOne;
        cache.hasActiveThreeDimensionalDetail = cache.gateOne > 1.0e-4;
        return cache;
    }
    case ArchetypeIdentifier::HumusCanopyFloor: {
        const auto& basis =
            detail::buildGlobalSeededRotationBasis(cache.planetSeed ^ detail::humusCanopyFloorBasisSeedSalt);
        const auto& frames =
            detail::buildGlobalIcosahedralAxisFrames(cache.planetSeed ^ detail::humusCanopyFloorFrameSeedSalt);
        const auto point = detail::evaluateHumusCanopyFloorPoint(cache.unitDirection, worldContext,
                                                                 cache.horizontalFilterWidthMeters, basis, frames);
        cache.gateThree = 1.0 - detail::evaluateHermiteSmoothStep(0.02, 0.25, point.streamWaterMask);
        cache.gateOne = detail::evaluateHermiteSmoothStep(0.14, 0.56, point.cutBankWallMask);
        cache.gateTwo = detail::evaluateHermiteSmoothStep(0.12, 0.56, point.moundSlumpMask);
        cache.referenceElevationOneMeters = cache.baseElevationMeters + point.gullyRimElevationOffsetMeters;
        cache.maximumDeltaBoundMeters = composition.threeDimensionalCachedClampMeters * cache.primaryWeight *
                                        cache.primaryNyquistWeight * cache.gateThree;
        cache.hasActiveThreeDimensionalDetail =
            cache.gateThree > 1.0e-4 && (cache.gateOne > 1.0e-4 || cache.gateTwo > 1.0e-4);
        return cache;
    }
    case ArchetypeIdentifier::BolideImpactField: {
        const auto& frames =
            detail::buildGlobalIcosahedralAxisFrames(cache.planetSeed ^ detail::bolideImpactFrameSeedSalt);
        const auto point = (preparedBolideCraters != nullptr && preparedBolideCraters->valid)
                               ? detail::evaluateBolideImpactPointPrepared(cache.unitDirection, worldContext,
                                                                           cache.horizontalFilterWidthMeters, frames,
                                                                           *preparedBolideCraters)
                               : detail::evaluateBolideImpactPoint(cache.unitDirection, worldContext,
                                                                   cache.horizontalFilterWidthMeters, frames);
        cache.gateOne = std::max({detail::evaluateHermiteSmoothStep(0.24, 0.72, point.rimScarpMask),
                                  detail::evaluateHermiteSmoothStep(0.22, 0.68, point.centralUpliftMask),
                                  0.65 * detail::evaluateHermiteSmoothStep(0.45, 0.85, point.radialRidgeCrestMask)}) *
                        (1.0 - 0.85 * point.craterFloorMask);
        cache.referenceElevationOneMeters = cache.baseElevationMeters + point.rimReferenceElevationOffsetMeters;
        cache.maximumDeltaBoundMeters = composition.threeDimensionalCachedClampMeters * cache.primaryWeight *
                                        cache.primaryNyquistWeight * cache.gateOne;
        cache.hasActiveThreeDimensionalDetail = cache.gateOne > 1.0e-4;
        return cache;
    }
    default:
        return cache;
    }
}

} // namespace derivean::engine::terrainArchetypes
