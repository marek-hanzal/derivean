#include "deposited-voxel-grid/fn/CommitDepositedVoxelGrid.hpp"

#include "ballistic-voxels/fn/EvaluateRadiativeVoxelCooling.hpp"
#include "deposited-voxel-grid/fn/DepositedVoxelChartProjection.hpp"
#include "deposited-voxel-grid/fn/EvaluateDepositedVoxelGrid.hpp"
#include "deposited-voxel-grid/fn/InternalDepositedVoxelPatchIndex.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::engine::depositedVoxelGrid {
namespace {

[[nodiscard]] std::expected<std::size_t, std::string> findOrCreateMatchingPatch(
    DepositedVoxelPatchHistoryChannel& patches, const ballisticVoxels::ActiveBallisticVoxel& voxel,
    double safeRadiusMeters) {
    for (std::size_t patchIndex = 0U; patchIndex < patches.size(); ++patchIndex) {
        const auto& candidate = patches[patchIndex];
        if (candidate.isMacroStreamEvent == voxel.isMacroStreamEvent &&
            (!voxel.isMacroStreamEvent || candidate.sourceImpactTimestamp == voxel.sourceImpactTimestamp) &&
            glm::dot(candidate.chartUpUnit, voxel.chartUpUnit) > 0.999999999 &&
            glm::dot(candidate.chartEastUnit, voxel.chartEastUnit) > 0.999999999) {
            return patchIndex;
        }
    }
    return patches.append(DepositedVoxelChartPatch{
        .causeEventIdentifier = voxel.causeHistoryEventIdentifier,
        .sourceImpactTimestamp = voxel.sourceImpactTimestamp,
        .chartUpUnit = voxel.chartUpUnit,
        .chartEastUnit = voxel.chartEastUnit,
        .chartSouthUnit = voxel.chartSouthUnit,
        .planetRadiusMeters = safeRadiusMeters,
        .isMacroStreamEvent = voxel.isMacroStreamEvent,
    });
}

} // namespace

std::expected<DepositedVoxelCommitResult, std::string> commitLandedVoxelIntoDepositedPatchChannelWithBatch(
    DepositedVoxelPatchHistoryChannel& patches, const ballisticVoxels::ActiveBallisticVoxel& voxel,
    double planetRadiusMeters, simulation::history::CausalEventBatch* eventBatchOut, std::uint64_t runIdentifier,
    simulation::history::HistoryDomainKind domainKind, simulation::history::HistoryEventKind eventKind,
    std::uint32_t sequenceIndex) {
    const std::uint8_t spanCells = std::clamp<std::uint8_t>(voxel.targetSpanCells, 1U, 4U);
    const double safeRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    auto targetPatchIndexResult = findOrCreateMatchingPatch(patches, voxel, safeRadiusMeters);
    if (!targetPatchIndexResult) {
        return std::unexpected(std::move(targetPatchIndexResult.error()));
    }
    const std::size_t targetPatchIndex = *targetPatchIndexResult;

    const liveSurfaceTime::ExactLiveSurfaceTimestamp arrivalTimestamp =
        liveSurfaceTime::advanceLiveSurfaceTimestamp(voxel.launchTimestamp, voxel.flightDurationSeconds);
    const double arrivalTemperatureKelvin = ballisticVoxels::evaluateRadiativelyCooledTemperatureKelvin(
        static_cast<double>(voxel.initialTemperatureKelvin), static_cast<double>(voxel.ambientTemperatureKelvin),
        voxel.radiativeCoolingRateCoefficient, voxel.flightDurationSeconds);
    const double cellAreaSquareMeters = depositedVoxelCellSizeMeters * depositedVoxelCellSizeMeters;
    double depositedVolumeCubicMeters = 0.0;

    auto& activePatch = patches[targetPatchIndex];
    for (std::uint8_t offsetY = 0U; offsetY < spanCells; ++offsetY) {
        for (std::uint8_t offsetX = 0U; offsetX < spanCells; ++offsetX) {
            const std::size_t slot = static_cast<std::size_t>(offsetY) * spanCells + offsetX;
            const float addedDeltaMeters = voxel.targetCellAddedHeightMeters[slot];
            if (!(addedDeltaMeters > 0.0f)) {
                continue;
            }
            depositedVolumeCubicMeters += static_cast<double>(addedDeltaMeters) * cellAreaSquareMeters;
            const std::int32_t cellX = voxel.targetBaseCellX + static_cast<std::int32_t>(offsetX);
            const std::int32_t cellY = voxel.targetBaseCellY + static_cast<std::int32_t>(offsetY);

            if (const auto* existingReadOnly = findDepositedVoxelColumn(activePatch, cellX, cellY);
                existingReadOnly != nullptr) {
                const std::size_t existingIndex =
                    static_cast<std::size_t>(existingReadOnly - activePatch.columns.data());
                auto& existing = activePatch.columns[existingIndex];
                const double existingTemperature = evaluateDepositedVoxelTemperatureKelvin(existing, arrivalTimestamp);
                existing.addedHeightMeters += addedDeltaMeters;
                existing.depositionTemperatureKelvin =
                    static_cast<float>(std::max(existingTemperature, arrivalTemperatureKelvin));
                existing.ambientTemperatureKelvin = voxel.ambientTemperatureKelvin;
                existing.radiativeCoolingRateCoefficient = voxel.radiativeCoolingRateCoefficient;
                existing.depositionTimestamp = arrivalTimestamp;
                existing.matteAlbedoRgb = voxel.matteAlbedoRgb;
                activePatch.maximumAddedHeightMeters =
                    std::max(activePatch.maximumAddedHeightMeters, existing.addedHeightMeters);
                continue;
            }

            detail::insertDepositedVoxelColumn(
                activePatch, DepositedVoxelColumn{
                                 .cellX = cellX,
                                 .cellY = cellY,
                                 .addedHeightMeters = addedDeltaMeters,
                                 .depositionTemperatureKelvin = static_cast<float>(arrivalTemperatureKelvin),
                                 .ambientTemperatureKelvin = voxel.ambientTemperatureKelvin,
                                 .radiativeCoolingRateCoefficient = voxel.radiativeCoolingRateCoefficient,
                                 .depositionTimestamp = arrivalTimestamp,
                                 .matteAlbedoRgb = voxel.matteAlbedoRgb,
                             });
        }
    }

    detail::refreshDepositedVoxelPatchBounds(activePatch);
    DepositedVoxelCommitResult commitResult{.patchIndex = targetPatchIndex};
    if (eventBatchOut != nullptr && depositedVolumeCubicMeters > 0.0) {
        const double targetWorldLength = glm::length(voxel.targetWorldPositionMeters);
        const glm::dvec3 landingDirectionUnit =
            (std::isfinite(targetWorldLength) && targetWorldLength > 1.0)
                ? (voxel.targetWorldPositionMeters / targetWorldLength)
                : computeChartPointUnitDirection(voxel.chartEastUnit, voxel.chartUpUnit, voxel.chartSouthUnit,
                                                 computeDepositedVoxelFootprintCenterMeters(
                                                     voxel.targetBaseCellX, voxel.targetBaseCellY, spanCells),
                                                 safeRadiusMeters);
        const bool usesLocalCause = voxel.pendingLocalCauseBatchIndex != simulation::history::noLocalCauseEventIndex;
        const simulation::history::LocalCausalEventEntry stagedEntry{
            .record =
                simulation::history::HistoryEventRecord{
                    .causeEventIdentifier = usesLocalCause ? simulation::history::invalidHistoryEventIdentifier
                                                           : voxel.causeHistoryEventIdentifier,
                    .domainKind = domainKind,
                    .eventKind = eventKind,
                    .position =
                        simulation::history::HistoryPosition{
                            .runIdentifier = runIdentifier,
                            .exactTimeSeconds = arrivalTimestamp.toExactSeconds(),
                            .clockModeIdentifier = 1U,
                            .phaseIdentifier = 3U,
                            .substepIndex = sequenceIndex,
                        },
                    .carrier = surfaceFlowPatch::makeSurfaceTileCarrierReference(landingDirectionUnit, safeRadiusMeters,
                                                                                 voxel.materialSeed),
                    .primaryQuantity = depositedVolumeCubicMeters,
                    .secondaryQuantity = arrivalTemperatureKelvin,
                    .payloadChannelIndex = targetPatchIndex,
                },
            .localCauseIndex =
                usesLocalCause ? voxel.pendingLocalCauseBatchIndex : simulation::history::noLocalCauseEventIndex,
            .stableLocalKey = packDepositedVoxelCoordinateKey(voxel.targetBaseCellX, voxel.targetBaseCellY),
            .mandatory = true,
        };
        commitResult.historyBatchIndex = eventBatchOut->entries.size();
        commitResult.emittedHistoryEvent = true;
        eventBatchOut->entries.push_back(stagedEntry);
    }
    return commitResult;
}

void commitLandedVoxelIntoDepositedPatchChannel(
    DepositedVoxelPatchHistoryChannel& patches, const ballisticVoxels::ActiveBallisticVoxel& voxel,
    double planetRadiusMeters, simulation::history::CausalHistoryLedger* historyLedger, std::uint64_t runIdentifier,
    simulation::history::HistoryDomainKind domainKind, simulation::history::HistoryEventKind eventKind) {
    simulation::history::CausalEventBatch singleEventBatch{};
    auto committedPatch = commitLandedVoxelIntoDepositedPatchChannelWithBatch(
        patches, voxel, planetRadiusMeters, historyLedger != nullptr ? &singleEventBatch : nullptr, runIdentifier,
        domainKind, eventKind);
    if (!committedPatch || historyLedger == nullptr || !committedPatch->emittedHistoryEvent) {
        return;
    }
    if (const auto committedHistory = historyLedger->recordEventBatch(singleEventBatch, runIdentifier, 0U);
        committedHistory && committedPatch->historyBatchIndex < committedHistory->assignedEventIdentifiers.size()) {
        auto& activePatch = patches[committedPatch->patchIndex];
        const std::uint64_t assignedIdentifier =
            committedHistory->assignedEventIdentifiers[committedPatch->historyBatchIndex];
        if (activePatch.historyEventIdentifier == simulation::history::invalidHistoryEventIdentifier) {
            activePatch.historyEventIdentifier = assignedIdentifier;
        }
        if (activePatch.causeEventIdentifier == simulation::history::invalidHistoryEventIdentifier) {
            activePatch.causeEventIdentifier = voxel.causeHistoryEventIdentifier;
        }
    }
}

} // namespace derivean::engine::depositedVoxelGrid
