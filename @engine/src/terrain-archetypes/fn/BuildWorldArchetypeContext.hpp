#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"
#include "terrain-archetypes/schema/LiveArchetypeEvents.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <limits>

namespace derivean::engine::terrainArchetypes {

// Applies orthogonal live DayTime surficial event overlays cleanly onto a base WorldArchetypeContext.
[[nodiscard]] WorldArchetypeContext applyLiveArchetypeEvents(const WorldArchetypeContext& baseContext,
                                                             const LiveArchetypeEvents& liveEvents) noexcept;

// Builds a read-only WorldArchetypeContext strictly from committed PlanetColumns state at columnIndex.
// Pass a precomputed seaLevelReferenceMetersOverride during batch sweeps to avoid redundant O(N) datum scans.
[[nodiscard]] WorldArchetypeContext buildWorldArchetypeContextFromPlanetColumn(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    const LiveArchetypeEvents& liveEvents = {},
    double seaLevelReferenceMetersOverride = std::numeric_limits<double>::quiet_NaN()) noexcept;

// Builds a WorldArchetypeContext from a quantized SurfaceVoxelColumn plus optional base column context and live events.
[[nodiscard]] WorldArchetypeContext buildWorldArchetypeContextFromSurfaceVoxelColumn(
    const surfaceExplorer::SurfaceVoxelColumn& voxelColumn, const core::Vector3Double& unitDirection,
    double planetRadiusMeters, const WorldArchetypeContext* baseColumnContext = nullptr,
    const LiveArchetypeEvents& liveEvents = {}) noexcept;

// Builds a WorldArchetypeContext from a full SurfaceMaterialSample (containing SurfaceVoxelColumn + live overlays).
// Pass a finite seaLevelReferenceMetersOverride to anchor inland and perched-lake samples to the global ocean datum;
// otherwise falls back to nearby or local water surface elevation when present.
[[nodiscard]] WorldArchetypeContext buildWorldArchetypeContextFromSurfaceMaterialSample(
    const surfaceExplorer::SurfaceMaterialSample& materialSample, const core::Vector3Double& unitDirection,
    double planetRadiusMeters, const LiveArchetypeEvents& liveEvents = {},
    double seaLevelReferenceMetersOverride = std::numeric_limits<double>::quiet_NaN()) noexcept;

} // namespace derivean::engine::terrainArchetypes
