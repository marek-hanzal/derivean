#pragma once

#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"

#include <cstdint>
#include <memory>

namespace derivean::simulation::sphericalMultigrid {

// Computes the exact minimal-rotation 2x2 tangent parallel-transport matrix mapping source (east, north)
// coordinates at sourceNormalUnit to target (east, north) coordinates at targetNormalUnit along their great circle.
[[nodiscard]] std::array<double, 4> computeParallelTransportRotation2x2(
    const core::Vector3Double& sourceNormalUnit, const core::Vector3Double& sourceEastUnit,
    const core::Vector3Double& sourceNorthUnit, const core::Vector3Double& targetNormalUnit,
    const core::Vector3Double& targetEastUnit, const core::Vector3Double& targetNorthUnit) noexcept;

// Acquires a cached immutable spherical geometric hierarchy covering subdivision levels 1 .. finestSubdivisionLevel.
[[nodiscard]] std::shared_ptr<const SphericalGridHierarchy> acquireSphericalGridHierarchy(
    std::uint32_t finestSubdivisionLevel);

} // namespace derivean::simulation::sphericalMultigrid
