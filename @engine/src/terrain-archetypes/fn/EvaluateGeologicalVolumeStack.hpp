#pragma once

#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::terrainArchetypes {

// Unified 5-pass 3D Geological VolumeStack evaluator (pure, thread-safe, zero heap allocations, 1T == NT bitwise
// deterministic): Pass 1 Warp -> Pass 2 Horizons -> Pass 3 Differential Erosion -> Pass 4 Fracture -> Pass 5 Mantle.
[[nodiscard]] GeologicalFieldSample evaluateGeologicalVolumeStack3D(
    const core::Vector3Double& worldPositionMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& baseGradientUnit, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext = {}) noexcept;

// Scalar signed-distance evaluator bitwise-identical to evaluateGeologicalVolumeStack3D(...).signedDistanceMeters for
// hot 19^3 Dual Contouring corner sweeps and 6-tap Hermite edge-normal evaluations.
[[nodiscard]] double evaluateGeologicalVolumeStackSignedDistanceMeters(
    const core::Vector3Double& worldPositionMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& baseGradientUnit, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext = {}) noexcept;

// Fast 2.5D-compatible surface projection for Band B CDLOD tiles sharing identical Pass 1 stratigraphicHeightMeters,
// Pass 2 horizon optics, and Pass 5 mantle while suppressing multi-valued overhang undercuts and sub-grid crack carves.
[[nodiscard]] GeologicalFieldSample evaluateGeologicalSurfaceProjection(
    const core::Vector3Double& surfaceWorldPositionMeters, const core::Vector3Double& surfaceNormalUnit,
    const PreparedGeologicalColumnStack& preparedColumn, const GeologicalStackRecipe& recipe,
    const ArchetypeLodContext& lodContext = {}) noexcept;

// Fast scalar-only Band B outer surface projection signed-distance query (skips optical evaluation on halo/coarse
// nodes).
[[nodiscard]] double evaluateGeologicalSurfaceProjectionSignedDistanceMeters(
    const core::Vector3Double& surfaceWorldPositionMeters, const core::Vector3Double& surfaceNormalUnit,
    const PreparedGeologicalColumnStack& preparedColumn, const GeologicalStackRecipe& recipe,
    const ArchetypeLodContext& lodContext = {}) noexcept;

} // namespace derivean::engine::terrainArchetypes
