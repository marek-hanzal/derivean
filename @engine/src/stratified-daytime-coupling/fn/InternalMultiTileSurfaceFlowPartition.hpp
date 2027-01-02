#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

// Exact sphere-projected column-to-flow-cell lookup tables and normalized partition-of-unity cell shares
// (sum_t flowCellShareByTile[t][cell] == 1.0 for every covered surface-flow cell) across overlapping tiles.
struct MultiTileSurfaceFlowPartition {
    std::vector<std::vector<std::uint32_t>> columnToFlowCellByTile{};
    std::vector<std::vector<double>> flowCellShareByTile{};
    std::vector<std::uint8_t> cellCoveredByAnyTile{};
    std::uint32_t carrierFluidPropertyRowIndex = 0U;
    bool valid = false;
};

[[nodiscard]] MultiTileSurfaceFlowPartition buildMultiTileSurfaceFlowPartition(
    std::span<const std::shared_ptr<const stratifiedContinuum::StratifiedMatterVolumeTile>> tiles,
    const surfaceFlowPatch::LocalSurfaceFlowPatch* activeSurfaceFlowPatch, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
