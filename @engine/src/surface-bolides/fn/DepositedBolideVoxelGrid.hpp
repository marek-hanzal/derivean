#pragma once

#include "ballistic-voxels/fn/EvaluateRadiativeVoxelCooling.hpp"
#include "deposited-voxel-grid/fn/CommitDepositedVoxelGrid.hpp"
#include "deposited-voxel-grid/fn/DepositedVoxelChartProjection.hpp"
#include "deposited-voxel-grid/fn/EvaluateDepositedVoxelGrid.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceBolides {

using ballisticVoxels::evaluateRadiativelyCooledTemperatureKelvin;
using depositedVoxelGrid::commitLandedVoxelIntoDepositedPatchChannel;
using depositedVoxelGrid::commitLandedVoxelIntoDepositedPatchChannelWithBatch;
using depositedVoxelGrid::computeBallisticEjectaCellDepositedVolumeCubicMeters;
using depositedVoxelGrid::computeChartPointUnitDirection;
using depositedVoxelGrid::computeDepositedVoxelBlockIndex;
using depositedVoxelGrid::computeDepositedVoxelFootprintCenterMeters;
using depositedVoxelGrid::computeVoxelGridWorldOrientation;
using depositedVoxelGrid::depositedVoxelCellSizeMeters;
using depositedVoxelGrid::depositedVoxelCellsPerMeter;
using depositedVoxelGrid::DepositedVoxelCommitResult;
using depositedVoxelGrid::evaluateDepositedVoxelTemperatureKelvin;
using depositedVoxelGrid::findDepositedVoxelColumn;
using depositedVoxelGrid::hashDepositedVoxelCoordinateKey;
using depositedVoxelGrid::packDepositedVoxelCoordinateKey;
using depositedVoxelGrid::projectDirectionToPatchChartMeters;
using depositedVoxelGrid::readBallisticEjectaPhysicalVolumeCubicMeters;
using depositedVoxelGrid::resolvePlanetFixedVoxelGridAnchor;
using depositedVoxelGrid::unpackDepositedVoxelCoordinateX;
using depositedVoxelGrid::unpackDepositedVoxelCoordinateY;

[[nodiscard]] inline std::size_t countTotalDepositedBolideVoxelColumns(const LiveBolideCraterLedger& ledger) noexcept {
    std::size_t total = 0U;
    for (const auto& patch : ledger.depositedVoxelPatches) {
        total += patch.columns.size();
    }
    return total;
}

void commitLandedBallisticEjectaIntoLedger(LiveBolideCraterLedger& ledger, const ActiveBallisticEjectaVoxel& ejecta,
                                           double planetRadiusMeters,
                                           simulation::history::CausalHistoryLedger* historyLedger = nullptr,
                                           std::uint64_t runIdentifier = 0U);

} // namespace derivean::engine::surfaceBolides
