#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"

#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/InternalArchetypeSurfaceMatterDispatch.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"

namespace derivean::engine::terrainArchetypes {

double evaluateArchetypeThreeDimensionalSignedDistanceDelta(const core::Vector3Double& queryWorldPositionMeters,
                                                            double queryElevationMeters,
                                                            double macroSurfaceElevationMeters,
                                                            const WorldArchetypeContext& worldContext,
                                                            const RegionalArchetypeWeights& regionalWeights,
                                                            double horizontalFilterWidthMeters) noexcept {
    const core::Vector3Double unitDirection =
        detail::resolveQuerySurfaceUnitDirection(queryWorldPositionMeters, worldContext);
    const ArchetypeThreeDimensionalColumnCache columnCache =
        prepareArchetypeThreeDimensionalColumnCache(unitDirection, macroSurfaceElevationMeters, worldContext,
                                                    regionalWeights, horizontalFilterWidthMeters, false, nullptr);
    return evaluateArchetypeThreeDimensionalSignedDistanceDeltaCached(queryWorldPositionMeters, queryElevationMeters,
                                                                      macroSurfaceElevationMeters, columnCache);
}

ArchetypeThreeDimensionalDetailSample evaluateArchetypeThreeDimensionalSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const core::Vector3Double& outwardUnitNormalWorld, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters) noexcept {
    static_cast<void>(macroSurfaceElevationMeters);
    static_cast<void>(outwardUnitNormalWorld);

    if (regionalWeights.isFallback) {
        return ArchetypeThreeDimensionalDetailSample{};
    }
    const core::Vector3Double unitDirection =
        detail::resolveQuerySurfaceUnitDirection(queryWorldPositionMeters, worldContext);
    switch (regionalWeights.primaryIdentifier) {
    case ArchetypeIdentifier::Fallback:
    case ArchetypeIdentifier::MoltenSilicateOcean:
    case ArchetypeIdentifier::LiquidWaterOcean:
        return ArchetypeThreeDimensionalDetailSample{};
    case ArchetypeIdentifier::OrogenicFoldBelt: {
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed);
        const auto axisWeights =
            detail::computeOrogenicAxisWeights(unitDirection, worldContext.tectonicStrikeWorldUnit, frames);
        const detail::OrogenicReliefPointSample pointSample = detail::evaluateOrogenicReliefPoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, frames, axisWeights);
        return detail::evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                                     upwardNormalCosine, worldContext, pointSample);
    }
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x5354524154494631ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x5354524154494632ULL);
        const detail::StratifiedIncisionPointSample pointSample = detail::evaluateStratifiedIncisionPoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        return detail::evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                                     upwardNormalCosine, worldContext, pointSample);
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x474C414349414C31ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x474C414349414C32ULL);
        const detail::GlacialCryospherePointSample pointSample = detail::evaluateGlacialCryospherePoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        return detail::evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                                     upwardNormalCosine, worldContext, pointSample);
    }
    case ArchetypeIdentifier::JointedArenitePillarField: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4152454E49544531ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4152454E49544532ULL);
        const detail::JointedArenitePointSample pointSample = detail::evaluateJointedArenitePoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        return detail::evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                                     upwardNormalCosine, worldContext, pointSample);
    }
    case ArchetypeIdentifier::CarbonateCascadeTerrace: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4341534341444531ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4341534341444532ULL);
        const detail::CarbonateCascadePointSample pointSample = detail::evaluateCarbonateCascadePoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        return detail::evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                                     upwardNormalCosine, worldContext, pointSample);
    }
    case ArchetypeIdentifier::HumusCanopyFloor: {
        const auto& basis =
            detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ detail::humusCanopyFloorBasisSeedSalt);
        const auto& frames =
            detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ detail::humusCanopyFloorFrameSeedSalt);
        const detail::HumusCanopyFloorPointSample pointSample = detail::evaluateHumusCanopyFloorPoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        return detail::evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                                     upwardNormalCosine, worldContext, pointSample);
    }
    case ArchetypeIdentifier::BolideImpactField: {
        const auto& frames =
            detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ detail::bolideImpactFrameSeedSalt);
        const detail::BolideImpactPointSample pointSample =
            detail::evaluateBolideImpactPoint(unitDirection, worldContext, horizontalFilterWidthMeters, frames);
        return detail::evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                                     upwardNormalCosine, worldContext, pointSample);
    }
    }
    return ArchetypeThreeDimensionalDetailSample{};
}

ArchetypeThreeDimensionalDetailSample evaluateArchetypeThreeDimensionalSurfaceMatterFromCachedPoint(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const core::Vector3Double& outwardUnitNormalWorld, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters, const ArchetypeCachedPointSample& cachedPoint) noexcept {
    if (regionalWeights.isFallback) {
        return ArchetypeThreeDimensionalDetailSample{};
    }
    if (!cachedPoint.valid || cachedPoint.cachedIdentifier != regionalWeights.primaryIdentifier) {
        return evaluateArchetypeThreeDimensionalSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters, outwardUnitNormalWorld,
            upwardNormalCosine, worldContext, regionalWeights, horizontalFilterWidthMeters);
    }
    return detail::dispatchCachedPointSampleSurfaceMatter(queryWorldPositionMeters, queryElevationMeters,
                                                          upwardNormalCosine, worldContext, cachedPoint);
}

} // namespace derivean::engine::terrainArchetypes
