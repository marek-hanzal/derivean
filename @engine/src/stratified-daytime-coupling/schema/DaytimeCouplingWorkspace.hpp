#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/FlatColumnBucketArena.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalPorousSurfaceExchangeHelpers.hpp"
#include "stratified-daytime-coupling/schema/CollapsedDebrisRecord.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimePhaseTransfers.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

inline constexpr std::uint32_t invalidTargetedDepositNodeIndex = std::numeric_limits<std::uint32_t>::max();

struct TargetedColumnDepositNode {
    TargetedColumnDeposit entry{};
    std::uint32_t nextNodeIndex = invalidTargetedDepositNodeIndex;
};

// Sparse flat-pooled per-column deposit list eliminating columnCount inner vectors while preserving
// exact deterministic insertion order and floor-elevation merging.
struct FlatColumnTargetedDepositTable {
    std::vector<std::uint32_t> headNodeIndices{};
    std::vector<TargetedColumnDepositNode> nodes{};

    void resetForColumns(std::size_t columnCount) {
        headNodeIndices.assign(columnCount, invalidTargetedDepositNodeIndex);
        nodes.clear();
    }

    void append(std::size_t columnIndex, double targetFloorElevationMeters, const MultiFluidDetachedDeposit& deposit) {
        if (!deposit.hasAnyMass()) {
            return;
        }
        const bool targetIsFinite = std::isfinite(targetFloorElevationMeters);
        std::uint32_t previousNodeIndex = invalidTargetedDepositNodeIndex;
        std::uint32_t cursor = headNodeIndices[columnIndex];
        while (cursor != invalidTargetedDepositNodeIndex) {
            TargetedColumnDeposit& existing = nodes[cursor].entry;
            const bool existingIsFinite = std::isfinite(existing.targetFloorElevationMeters);
            if ((!targetIsFinite && !existingIsFinite) ||
                (targetIsFinite && existingIsFinite &&
                 std::abs(existing.targetFloorElevationMeters - targetFloorElevationMeters) <=
                     stratifiedContinuum::verticalContactToleranceMeters * 10.0)) {
                mergeMultiFluidDetachedDeposits(existing.deposit, deposit);
                return;
            }
            previousNodeIndex = cursor;
            cursor = nodes[cursor].nextNodeIndex;
        }
        const auto newNodeIndex = static_cast<std::uint32_t>(nodes.size());
        nodes.push_back(TargetedColumnDepositNode{
            .entry =
                TargetedColumnDeposit{
                    .targetFloorElevationMeters = targetFloorElevationMeters,
                    .deposit = deposit,
                },
            .nextNodeIndex = invalidTargetedDepositNodeIndex,
        });
        if (previousNodeIndex == invalidTargetedDepositNodeIndex) {
            headNodeIndices[columnIndex] = newNodeIndex;
        } else {
            nodes[previousNodeIndex].nextNodeIndex = newNodeIndex;
        }
    }
};

// Thread-local reusable daytime-coupling scratch arenas avoiding per-step nested heap allocations.
struct DaytimeCouplingWorkspace {
    FlatColumnTargetedDepositTable incomingDeposits{};
    stratifiedContinuum::FlatChunkedColumnEvents<SpringDischargePacket> springPackets{};
    stratifiedContinuum::FlatChunkedColumnEvents<BankImbibitionRequest> bankRequests{};
    stratifiedContinuum::FlatChunkedColumnEvents<CollapsedDebrisRecord> debrisRecords{};
    std::vector<std::uint8_t> columnTouched{};
    std::vector<std::uint8_t> columnExcavated{};
    std::vector<CoupledDaytimePhaseTransfers> chunkPhaseTransfers{};
    std::vector<double> chunkPrecipitatedSolid{};
    std::vector<double> chunkSolidifiedFluid{};
    std::vector<std::uint64_t> chunkCollapsedCounts{};
    std::vector<std::uint64_t> chunkFracturedCounts{};
    std::vector<double> chunkBallisticSolid{};
    std::vector<std::array<double, stratifiedContinuum::maximumCarrierFluidRows>> chunkBallisticFluidByRow{};
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>> chunkBallisticSolutes{};
    std::vector<double> chunkDrainedSolid{};
    std::vector<std::array<double, stratifiedContinuum::maximumCarrierFluidRows>> chunkDrainedFluidByRow{};
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>> chunkDrainedSolutes{};
};

[[nodiscard]] inline DaytimeCouplingWorkspace& acquireDaytimeCouplingWorkspace() {
    thread_local DaytimeCouplingWorkspace workspace{};
    return workspace;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
