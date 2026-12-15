#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/MatterSnapshot.hpp"
#include "matter/schema/PointProperties.hpp"
#include "matter/schema/PointQueryResult.hpp"
#include "sphere-bvh/schema/ColumnRayHit.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <string>

namespace derivean::world {

[[nodiscard]] inline std::size_t cellCount(const MaterialFields& fields) noexcept {
    return fields.volumeCubicMeters.size();
}

[[nodiscard]] inline std::span<const ComponentMass> componentsAt(const MaterialFields& fields,
                                                                 std::size_t cellIndex) noexcept {
    const std::size_t beginOffset = fields.componentOffsets[cellIndex];
    const std::size_t endOffset = fields.componentOffsets[cellIndex + 1U];
    return std::span<const ComponentMass>(fields.components).subspan(beginOffset, endOffset - beginOffset);
}

[[nodiscard]] double cellMassKilograms(const MaterialFields& fields, std::size_t cellIndex) noexcept;
[[nodiscard]] PointProperties pointProperties(const MaterialFields& fields, std::size_t cellIndex) noexcept;

[[nodiscard]] std::expected<void, std::string> validateMaterialFields(const MaterialFields& fields);
[[nodiscard]] std::expected<MatterView, std::string> makeMatterView(MaterialFields fields);

// O(log N) point query using 20-root 4-ary Delaunay hierarchy + radial binary search.
[[nodiscard]] PointQueryResult queryPoint(const MatterSnapshot& snapshot,
                                          const core::Vector3Double& positionMeters) noexcept;

// O(log N) direction lookup returning the surface column, surface cell index, and surface radius.
[[nodiscard]] PointQueryResult querySurfaceAtDirection(const MatterSnapshot& snapshot,
                                                       const core::Vector3Double& unitDirection) noexcept;

// Fast 4-ary Bounding-Sphere BVH raycast against Voronoi surface columns.
[[nodiscard]] std::optional<sphereBvh::ColumnRayHit> traceSurfaceRay(const MatterSnapshot& snapshot,
                                                                     const core::Vector3Double& originMeters,
                                                                     const core::Vector3Double& unitDirection) noexcept;

} // namespace derivean::world
