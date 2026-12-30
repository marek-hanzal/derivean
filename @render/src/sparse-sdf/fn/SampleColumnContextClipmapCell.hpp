#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "sparse-sdf/schema/SparseSdfGpuSchemas.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"

#include <cstdint>

namespace derivean::render::sparseSdf {

struct EvaluatedColumnContextSample {
    GpuColumnContextCell cell{};
    engine::terrainArchetypes::GeologicalStackRecipe recipe{};
    engine::terrainArchetypes::SharedColumnHorizonProfile horizons{};
    float upwardMarginMeters = 2.0f;
    float downwardMarginMeters = 2.0f;
};

[[nodiscard]] EvaluatedColumnContextSample sampleColumnContextClipmapCell(
    double eastMeters, double southMeters, float cellSpacingMeters,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, bool hasValidPlanetary,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState, std::uint32_t& triangleHintInOut,
    engine::terrainArchetypes::DirectColumnTriangleCache& triangleCache) noexcept;

} // namespace derivean::render::sparseSdf
