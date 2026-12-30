#pragma once

#include "terrain-archetypes/fn/InternalArchetypeVolumeBuilder.hpp"
#include "terrain-archetypes/fn/InternalBolideAndAreniteProjections.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeProjection.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorProjection.hpp"
#include "terrain-archetypes/fn/InternalOrogenicAndGlacialProjections.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionProjection.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalDetailSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <variant>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const OrogenicReliefPointSample& pointSample) noexcept {
    return buildThreeDimensionalDetailSampleFromMatter(projectOrogenicFoldBeltSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext, true));
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const StratifiedIncisionPointSample& pointSample) noexcept {
    return buildThreeDimensionalDetailSampleFromMatter(projectStratifiedIncisionSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample.caprockElevationOffsetMeters,
        pointSample.trunkNormalizedCoordinate, worldContext, pointSample.talusFanWeight,
        pointSample.verticalFluteMask));
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const GlacialCryospherePointSample& pointSample) noexcept {
    return buildThreeDimensionalDetailSampleFromMatter(projectGlacialCryosphereSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext));
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const JointedArenitePointSample& pointSample) noexcept {
    return buildThreeDimensionalDetailSampleFromMatter(projectJointedAreniteSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext));
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const CarbonateCascadePointSample& pointSample) noexcept {
    return buildThreeDimensionalDetailSampleFromMatter(projectCarbonateCascadeSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext));
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const HumusCanopyFloorPointSample& pointSample) noexcept {
    return buildThreeDimensionalDetailSampleFromMatter(projectHumusCanopyFloorSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext));
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample evaluateArchetypeSurfaceMatterFromPointSample(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const BolideImpactPointSample& pointSample) noexcept {
    return buildThreeDimensionalDetailSampleFromMatter(projectBolideImpactSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext));
}

[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample dispatchCachedPointSampleSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const ArchetypeCachedPointSample& cachedPoint) noexcept {
    return std::visit(
        [&](const auto& sample) noexcept -> ArchetypeThreeDimensionalDetailSample {
            if constexpr (std::is_same_v<std::decay_t<decltype(sample)>, std::monostate>) {
                return ArchetypeThreeDimensionalDetailSample{};
            } else {
                return evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                                     upwardNormalCosine, worldContext, sample);
            }
        },
        cachedPoint.payload);
}

} // namespace derivean::engine::terrainArchetypes::detail
