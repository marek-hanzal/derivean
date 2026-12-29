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

// Fast 2.5D-compatible surface projection for Band B CDLOD tiles sharing identical stratigraphicHeightMeters and
// horizon optics while automatically Nyquist-attenuating sub-grid 3D overhangs and joint crevices.
[[nodiscard]] GeologicalFieldSample evaluateGeologicalSurfaceProjection(
    const core::Vector3Double& surfaceWorldPositionMeters, const core::Vector3Double& surfaceNormalUnit,
    const PreparedGeologicalColumnStack& preparedColumn, const GeologicalStackRecipe& recipe,
    const ArchetypeLodContext& lodContext = {}) noexcept;

} // namespace derivean::engine::terrainArchetypes
