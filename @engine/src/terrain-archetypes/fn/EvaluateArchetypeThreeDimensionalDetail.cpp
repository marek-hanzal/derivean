#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalArchetypeSurfaceMatterDispatch.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactDetail.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeDetail.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereDetail.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorDetail.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteDetail.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicDetail.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::engine::terrainArchetypes {
namespace {

[[nodiscard]] core::Vector3Double resolveQueryUnitDirection(const core::Vector3Double& queryWorldPositionMeters,
                                                            const WorldArchetypeContext& worldContext) noexcept {
    return detail::sanitizeUnitDirectionVector(core::finitePosition(queryWorldPositionMeters) &&
                                                       core::computeVectorLength(queryWorldPositionMeters) > 1.0
                                                   ? queryWorldPositionMeters
                                                   : worldContext.unitDirection);
}

} // namespace

double evaluateArchetypeThreeDimensionalSignedDistanceDelta(const core::Vector3Double& queryWorldPositionMeters,
                                                            double queryElevationMeters,
                                                            double macroSurfaceElevationMeters,
                                                            const WorldArchetypeContext& worldContext,
                                                            const RegionalArchetypeWeights& regionalWeights,
                                                            double horizontalFilterWidthMeters) noexcept {
    if (regionalWeights.isFallback) {
        return 0.0;
    }
    const double nearFieldGate = detail::evaluateThreeDimensionalFilterGate(horizontalFilterWidthMeters);
    if (!(nearFieldGate > 1.0e-5)) {
        return 0.0;
    }
    const double primaryWeight =
        nearFieldGate *
        static_cast<double>(regionalWeights.weights[archetypeIdentifierIndex(regionalWeights.primaryIdentifier)]);
    switch (regionalWeights.primaryIdentifier) {
    case ArchetypeIdentifier::Fallback:
    case ArchetypeIdentifier::MoltenSilicateOcean:
    case ArchetypeIdentifier::LiquidWaterOcean:
        return 0.0;
    case ArchetypeIdentifier::OrogenicFoldBelt:
        return primaryWeight * detail::evaluateOrogenicThreeDimensionalSignedDistanceDelta(
                                   queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters,
                                   worldContext, horizontalFilterWidthMeters);
    case ArchetypeIdentifier::StratifiedFluvialIncision:
        return primaryWeight * detail::evaluateStratifiedIncisionThreeDimensionalSignedDistanceDelta(
                                   queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters,
                                   worldContext, horizontalFilterWidthMeters);
    case ArchetypeIdentifier::GlacialCryosphereTrough:
        return primaryWeight * detail::evaluateGlacialCryosphereThreeDimensionalSignedDistanceDelta(
                                   queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters,
                                   worldContext, horizontalFilterWidthMeters);
    case ArchetypeIdentifier::JointedArenitePillarField:
        return primaryWeight * detail::evaluateJointedAreniteThreeDimensionalSignedDistanceDelta(
                                   queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters,
                                   worldContext, horizontalFilterWidthMeters);
    case ArchetypeIdentifier::CarbonateCascadeTerrace:
        return primaryWeight * detail::evaluateCarbonateCascadeThreeDimensionalSignedDistanceDelta(
                                   queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters,
                                   worldContext, horizontalFilterWidthMeters);
    case ArchetypeIdentifier::HumusCanopyFloor:
        return primaryWeight * detail::evaluateHumusCanopyFloorThreeDimensionalSignedDistanceDelta(
                                   queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters,
                                   worldContext, horizontalFilterWidthMeters);
    case ArchetypeIdentifier::BolideImpactField:
        return primaryWeight * detail::evaluateBolideImpactThreeDimensionalSignedDistanceDelta(
                                   queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters,
                                   worldContext, horizontalFilterWidthMeters);
    }
    return 0.0;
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
    const core::Vector3Double unitDirection = resolveQueryUnitDirection(queryWorldPositionMeters, worldContext);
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
