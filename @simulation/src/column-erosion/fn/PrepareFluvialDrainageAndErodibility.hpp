#pragma once

#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnErosion::detail {

// Evaluates per-column unloaded bedrock elevation, effective hydraulic surface, Budyko net runoff surplus,
// lithologic/structural erodibility, steepest-descent DAG topology, and descending (elevation, cellIndex) order.
// Returns false immediately when no subaerial sub-boiling unfrozen column produces positive runoff.
[[nodiscard]] bool prepareFluvialDrainageAndErodibility(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    const columnHydrosphere::HydrosphereErosionClimateContext& climateContext, std::size_t cellChunkSize,
    ColumnErosionWorkspace& workspace, core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnErosion::detail
