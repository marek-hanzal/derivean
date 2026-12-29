#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactCatalog.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactMatter.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeMatter.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereMatter.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorMatter.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteMatter.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicSurfaceMatter.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionMatter.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalDetailSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <variant>

namespace derivean::engine::terrainArchetypes::detail {

template <typename MatterResult>
[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample populateThreeDimensionalDetailSample(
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

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const OrogenicReliefPointSample& pointSample) noexcept {
    const double localFoliation =
        std::clamp(0.78 * pointSample.foliationPhase +
                       0.22 * (0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 34.0,
                                                                            worldContext.planetSeed ^ 0x464F4C39ULL)),
                   0.0, 1.0);
    const OrogenicGeomorphologyFactors geomorphology{
        .talusApronWeight = pointSample.talusApronWeight,
        .cirqueBowlWeight = pointSample.cirqueBowlWeight,
        .foliationPhase = localFoliation,
        .couloirConcavity = pointSample.couloirConcavity,
        .buttressExposure = pointSample.buttressExposure,
        .structuralBenchMask = pointSample.structuralBenchMask,
    };
    const OrogenicSurfaceMatterResult matter = evaluateOrogenicSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, geomorphology, worldContext);
    return populateThreeDimensionalDetailSample(matter, 0.0f, matter.snowIceCoverFraction);
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const StratifiedIncisionPointSample& pointSample) noexcept {
    const StratifiedIncisionMatterResult matter = evaluateStratifiedIncisionSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample.caprockElevationOffsetMeters,
        pointSample.trunkNormalizedCoordinate, worldContext, pointSample.talusFanWeight, pointSample.verticalFluteMask);
    return populateThreeDimensionalDetailSample(matter, matter.wetnessFraction, 0.0f);
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const GlacialCryospherePointSample& pointSample) noexcept {
    const GlacialCryosphereMatterResult matter = evaluateGlacialCryosphereSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
    return populateThreeDimensionalDetailSample(matter, 0.0f, matter.snowIceCoverFraction);
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const JointedArenitePointSample& pointSample) noexcept {
    const JointedAreniteMatterResult matter = evaluateJointedAreniteSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
    return populateThreeDimensionalDetailSample(matter, matter.wetnessFraction, 0.0f);
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const CarbonateCascadePointSample& pointSample) noexcept {
    const CarbonateCascadeMatterResult matter = evaluateCarbonateCascadeSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
    return populateThreeDimensionalDetailSample(matter, matter.wetnessFraction, 0.0f);
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const HumusCanopyFloorPointSample& pointSample) noexcept {
    const HumusCanopyFloorMatterResult matter = evaluateHumusCanopyFloorSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
    return populateThreeDimensionalDetailSample(matter, matter.wetnessFraction, 0.0f);
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const BolideImpactPointSample& pointSample) noexcept {
    const BolideImpactMatterResult matter = evaluateBolideImpactSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
    return populateThreeDimensionalDetailSample(matter, 0.0f, matter.snowIceCoverFraction);
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample dispatchCachedPointSampleSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const ArchetypeCachedPointSample& cachedPoint) noexcept {
    if (const auto* sample = std::get_if<OrogenicReliefPointSample>(&cachedPoint.payload)) {
        return evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                             upwardNormalCosine, worldContext, *sample);
    }
    if (const auto* sample = std::get_if<StratifiedIncisionPointSample>(&cachedPoint.payload)) {
        return evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                             upwardNormalCosine, worldContext, *sample);
    }
    if (const auto* sample = std::get_if<GlacialCryospherePointSample>(&cachedPoint.payload)) {
        return evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                             upwardNormalCosine, worldContext, *sample);
    }
    if (const auto* sample = std::get_if<JointedArenitePointSample>(&cachedPoint.payload)) {
        return evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                             upwardNormalCosine, worldContext, *sample);
    }
    if (const auto* sample = std::get_if<CarbonateCascadePointSample>(&cachedPoint.payload)) {
        return evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                             upwardNormalCosine, worldContext, *sample);
    }
    if (const auto* sample = std::get_if<HumusCanopyFloorPointSample>(&cachedPoint.payload)) {
        return evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                             upwardNormalCosine, worldContext, *sample);
    }
    if (const auto* sample = std::get_if<BolideImpactPointSample>(&cachedPoint.payload)) {
        return evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                             upwardNormalCosine, worldContext, *sample);
    }
    return ArchetypeThreeDimensionalDetailSample{};
}

} // namespace derivean::engine::terrainArchetypes::detail
