#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactDetail.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactMatter.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeDetail.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeMatter.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereDetail.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereMatter.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorDetail.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorMatter.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteDetail.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteMatter.hpp"
#include "terrain-archetypes/fn/InternalOrogenicDetail.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicSurfaceMatter.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionMatter.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::terrainArchetypes {
namespace {

[[nodiscard]] core::Vector3Double resolveQueryUnitDirection(const core::Vector3Double& queryWorldPositionMeters,
                                                            const WorldArchetypeContext& worldContext) noexcept {
    return detail::sanitizeUnitDirectionVector(core::finitePosition(queryWorldPositionMeters) &&
                                                       core::computeVectorLength(queryWorldPositionMeters) > 1.0
                                                   ? queryWorldPositionMeters
                                                   : worldContext.unitDirection);
}

template <typename MatterResult>
[[nodiscard]] ArchetypeThreeDimensionalDetailSample populateThreeDimensionalDetailSample(
    const MatterResult& matter, float wetnessFraction, float snowIceCoverFraction) noexcept {
    return ArchetypeThreeDimensionalDetailSample{
        .hasMaterialOverride = true,
        .linearAlbedoRgb = matter.linearAlbedoRgb,
        .roughness = matter.roughness,
        .wetnessFraction = wetnessFraction,
        .snowIceCoverFraction = snowIceCoverFraction,
        .stratigraphicBandPhase = matter.stratigraphicBandPhase,
        .primaryMatterClass = matter.primaryMatterClass,
        .secondaryMatterClass = matter.secondaryMatterClass,
        .secondaryMatterBlend = matter.secondaryMatterBlend,
    };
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
        const auto frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed);
        const auto axisWeights =
            detail::computeOrogenicAxisWeights(unitDirection, worldContext.tectonicStrikeWorldUnit, frames);
        const detail::OrogenicReliefPointSample pointSample = detail::evaluateOrogenicReliefPoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, frames, axisWeights);
        const double localFoliation = std::clamp(
            0.78 * pointSample.foliationPhase +
                0.22 * (0.5 + 0.5 * detail::evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 34.0,
                                                                             worldContext.planetSeed ^ 0x464F4C39ULL)),
            0.0, 1.0);
        const detail::OrogenicGeomorphologyFactors geomorphology{
            .talusApronWeight = pointSample.talusApronWeight,
            .cirqueBowlWeight = pointSample.cirqueBowlWeight,
            .foliationPhase = localFoliation,
            .couloirConcavity = pointSample.couloirConcavity,
            .buttressExposure = pointSample.buttressExposure,
            .structuralBenchMask = pointSample.structuralBenchMask,
        };
        const detail::OrogenicSurfaceMatterResult matter = detail::evaluateOrogenicSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, geomorphology, worldContext);
        return populateThreeDimensionalDetailSample(matter, 0.0f, matter.snowIceCoverFraction);
    }
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        const auto basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x5354524154494631ULL);
        const auto frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x5354524154494632ULL);
        const detail::StratifiedIncisionPointSample pointSample = detail::evaluateStratifiedIncisionPoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        const detail::StratifiedIncisionMatterResult matter = detail::evaluateStratifiedIncisionSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine,
            pointSample.caprockElevationOffsetMeters, pointSample.trunkNormalizedCoordinate, worldContext,
            pointSample.talusFanWeight, pointSample.verticalFluteMask);
        return populateThreeDimensionalDetailSample(matter, matter.wetnessFraction, 0.0f);
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        const auto basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x474C414349414C31ULL);
        const auto frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x474C414349414C32ULL);
        const detail::GlacialCryospherePointSample pointSample = detail::evaluateGlacialCryospherePoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        const detail::GlacialCryosphereMatterResult matter = detail::evaluateGlacialCryosphereSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
        return populateThreeDimensionalDetailSample(matter, 0.0f, matter.snowIceCoverFraction);
    }
    case ArchetypeIdentifier::JointedArenitePillarField: {
        const auto basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4152454E49544531ULL);
        const auto frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4152454E49544532ULL);
        const detail::JointedArenitePointSample pointSample = detail::evaluateJointedArenitePoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        const detail::JointedAreniteMatterResult matter = detail::evaluateJointedAreniteSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
        return populateThreeDimensionalDetailSample(matter, matter.wetnessFraction, 0.0f);
    }
    case ArchetypeIdentifier::CarbonateCascadeTerrace: {
        const auto basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4341534341444531ULL);
        const auto frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4341534341444532ULL);
        const detail::CarbonateCascadePointSample pointSample = detail::evaluateCarbonateCascadePoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        const detail::CarbonateCascadeMatterResult matter = detail::evaluateCarbonateCascadeSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
        return populateThreeDimensionalDetailSample(matter, matter.wetnessFraction, 0.0f);
    }
    case ArchetypeIdentifier::HumusCanopyFloor: {
        const auto basis =
            detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ detail::humusCanopyFloorBasisSeedSalt);
        const auto frames =
            detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ detail::humusCanopyFloorFrameSeedSalt);
        const detail::HumusCanopyFloorPointSample pointSample = detail::evaluateHumusCanopyFloorPoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        const detail::HumusCanopyFloorMatterResult matter = detail::evaluateHumusCanopyFloorSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
        return populateThreeDimensionalDetailSample(matter, matter.wetnessFraction, 0.0f);
    }
    case ArchetypeIdentifier::BolideImpactField: {
        const auto& frames =
            detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ detail::bolideImpactFrameSeedSalt);
        const detail::BolideImpactPointSample pointSample =
            detail::evaluateBolideImpactPoint(unitDirection, worldContext, horizontalFilterWidthMeters, frames);
        const detail::BolideImpactMatterResult matter = detail::evaluateBolideImpactSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
        return populateThreeDimensionalDetailSample(matter, 0.0f, matter.snowIceCoverFraction);
    }
    }
    return ArchetypeThreeDimensionalDetailSample{};
}

} // namespace derivean::engine::terrainArchetypes
