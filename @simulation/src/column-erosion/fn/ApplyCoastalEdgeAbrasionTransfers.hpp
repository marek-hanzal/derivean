#pragma once

#include "column-erosion/fn/EvaluateCoastalWaveAbrasion.hpp"
#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnErosion::detail {

// Enforces per-cell coastal donor limits (500 m bedrock floor, shelf-elevation floor, <= 12% substep cap),
// finalizes antisymmetric EdgeErosionTransfer records, and commits via zero-scatter parallel cell gather.
[[nodiscard]] CoastalAbrasionStepResult applyCoastalEdgeAbrasionTransfers(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::size_t cellChunkSize, std::size_t edgeChunkSize, ColumnErosionWorkspace& workspace,
    core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnErosion::detail
