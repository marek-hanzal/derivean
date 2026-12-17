#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"

#include "history/service/CausalHistoryLedger.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::engine::surfaceBolides {
namespace {

void rebuildDepositedVoxelPatchHashTable(DepositedBolideVoxelChartPatch& patch, std::size_t minimumCapacity) {
    std::size_t slotCount = 64U;
    while (slotCount < minimumCapacity * 2U) {
        slotCount <<= 1U;
    }
    patch.cellHashSlots.assign(slotCount, invalidDepositedVoxelColumnIndex);
    const std::size_t slotMask = slotCount - 1U;
    for (std::uint32_t columnIndex = 0U; columnIndex < static_cast<std::uint32_t>(patch.columns.size());
         ++columnIndex) {
        const auto& column = patch.columns[columnIndex];
        std::size_t slotIndex = static_cast<std::size_t>(hashDepositedVoxelCoordinateKey(
                                    packDepositedVoxelCoordinateKey(column.cellX, column.cellY))) &
                                slotMask;
        while (patch.cellHashSlots[slotIndex] != invalidDepositedVoxelColumnIndex) {
            slotIndex = (slotIndex + 1U) & slotMask;
        }
        patch.cellHashSlots[slotIndex] = columnIndex;
    }
}

void refreshDepositedVoxelPatchBounds(DepositedBolideVoxelChartPatch& patch) noexcept {
    if (patch.columns.empty()) {
        patch.boundingRadiusMeters = 0.0;
        patch.minimumNormalDot = 1.0;
        patch.maximumAddedHeightMeters = 0.0f;
        return;
    }
    const double centerEast =
        0.5 * static_cast<double>(patch.minimumCellX + patch.maximumCellX + 1) * depositedVoxelCellSizeMeters;
    const double centerSouth =
        0.5 * static_cast<double>(patch.minimumCellY + patch.maximumCellY + 1) * depositedVoxelCellSizeMeters;
    const double halfSpanEast =
        0.5 * static_cast<double>(patch.maximumCellX - patch.minimumCellX + 1) * depositedVoxelCellSizeMeters;
    const double halfSpanSouth =
        0.5 * static_cast<double>(patch.maximumCellY - patch.minimumCellY + 1) * depositedVoxelCellSizeMeters;
    const glm::dvec3 centerUnit =
        computeChartPointUnitDirection(patch.chartEastUnit, patch.chartUpUnit, patch.chartSouthUnit,
                                       {centerEast, centerSouth}, patch.planetRadiusMeters);
    patch.boundingCenterDirection = {centerUnit.x, centerUnit.y, centerUnit.z};
    patch.boundingRadiusMeters = std::hypot(halfSpanEast, halfSpanSouth) + 1.0;
    const double angularExtent = std::min(
        (patch.boundingRadiusMeters * 1.04 + 2.0) / std::max(patch.planetRadiusMeters, 10'000.0), std::numbers::pi);
    patch.minimumNormalDot = std::cos(angularExtent);
}

} // namespace

void commitLandedVoxelIntoDepositedPatchChannel(DepositedBolideVoxelPatchHistoryChannel& patches,
                                                const ActiveBallisticEjectaVoxel& ejecta, double planetRadiusMeters,
                                                simulation::history::CausalHistoryLedger* historyLedger,
                                                std::uint64_t runIdentifier,
                                                simulation::history::HistoryDomainKind domainKind,
                                                simulation::history::HistoryEventKind eventKind) {
    const std::uint8_t spanCells = std::clamp<std::uint8_t>(ejecta.targetSpanCells, 1U, 4U);
    std::size_t targetPatchIndex = patches.size();
    for (std::size_t patchIndex = 0U; patchIndex < patches.size(); ++patchIndex) {
        const auto& candidate = patches[patchIndex];
        if (glm::dot(candidate.chartUpUnit, ejecta.chartUpUnit) > 0.999999999 &&
            glm::dot(candidate.chartEastUnit, ejecta.chartEastUnit) > 0.999999999) {
            targetPatchIndex = patchIndex;
            break;
        }
    }
    if (targetPatchIndex == patches.size()) {
        auto appended = patches.append(DepositedBolideVoxelChartPatch{
            .causeEventIdentifier = ejecta.causeHistoryEventIdentifier,
            .chartUpUnit = ejecta.chartUpUnit,
            .chartEastUnit = ejecta.chartEastUnit,
            .chartSouthUnit = ejecta.chartSouthUnit,
            .planetRadiusMeters = std::max(planetRadiusMeters, 10'000.0),
        });
        if (!appended) {
            return;
        }
        targetPatchIndex = *appended;
    }

    const ExactBolideTimestamp arrivalTimestamp =
        advanceBolideTimestamp(ejecta.launchTimestamp, ejecta.flightDurationSeconds);
    const double arrivalTemperatureKelvin = evaluateRadiativelyCooledTemperatureKelvin(
        static_cast<double>(ejecta.initialTemperatureKelvin), static_cast<double>(ejecta.ambientTemperatureKelvin),
        ejecta.radiativeCoolingRateCoefficient, ejecta.flightDurationSeconds);
    const double cellAreaSquareMeters = depositedVoxelCellSizeMeters * depositedVoxelCellSizeMeters;
    double depositedVolumeCubicMeters = 0.0;

    auto& activePatch = patches[targetPatchIndex];
    for (std::uint8_t offsetY = 0U; offsetY < spanCells; ++offsetY) {
        for (std::uint8_t offsetX = 0U; offsetX < spanCells; ++offsetX) {
            const std::size_t slot = static_cast<std::size_t>(offsetY) * spanCells + offsetX;
            const float addedDeltaMeters = ejecta.targetCellAddedHeightMeters[slot];
            if (!(addedDeltaMeters > 0.0f)) {
                continue;
            }
            depositedVolumeCubicMeters += static_cast<double>(addedDeltaMeters) * cellAreaSquareMeters;
            const std::int32_t cellX = ejecta.targetBaseCellX + static_cast<std::int32_t>(offsetX);
            const std::int32_t cellY = ejecta.targetBaseCellY + static_cast<std::int32_t>(offsetY);

            if (const auto* existingReadOnly = findDepositedVoxelColumn(activePatch, cellX, cellY);
                existingReadOnly != nullptr) {
                const std::size_t existingIndex =
                    static_cast<std::size_t>(existingReadOnly - activePatch.columns.data());
                auto& existing = activePatch.columns[existingIndex];
                const double existingTemperature = evaluateDepositedVoxelTemperatureKelvin(existing, arrivalTimestamp);
                existing.addedHeightMeters += addedDeltaMeters;
                existing.depositionTemperatureKelvin =
                    static_cast<float>(std::max(existingTemperature, arrivalTemperatureKelvin));
                existing.ambientTemperatureKelvin = ejecta.ambientTemperatureKelvin;
                existing.radiativeCoolingRateCoefficient = ejecta.radiativeCoolingRateCoefficient;
                existing.depositionTimestamp = arrivalTimestamp;
                existing.matteAlbedoRgb = ejecta.matteAlbedoRgb;
                activePatch.maximumAddedHeightMeters =
                    std::max(activePatch.maximumAddedHeightMeters, existing.addedHeightMeters);
                continue;
            }

            const bool wasEmpty = activePatch.columns.empty();
            const std::uint32_t newColumnIndex = static_cast<std::uint32_t>(activePatch.columns.size());
            activePatch.columns.push_back(DepositedBolideVoxelColumn{
                .cellX = cellX,
                .cellY = cellY,
                .addedHeightMeters = addedDeltaMeters,
                .depositionTemperatureKelvin = static_cast<float>(arrivalTemperatureKelvin),
                .ambientTemperatureKelvin = ejecta.ambientTemperatureKelvin,
                .radiativeCoolingRateCoefficient = ejecta.radiativeCoolingRateCoefficient,
                .depositionTimestamp = arrivalTimestamp,
                .matteAlbedoRgb = ejecta.matteAlbedoRgb,
            });
            if (wasEmpty) {
                activePatch.minimumCellX = cellX;
                activePatch.maximumCellX = cellX;
                activePatch.minimumCellY = cellY;
                activePatch.maximumCellY = cellY;
            } else {
                activePatch.minimumCellX = std::min(activePatch.minimumCellX, cellX);
                activePatch.maximumCellX = std::max(activePatch.maximumCellX, cellX);
                activePatch.minimumCellY = std::min(activePatch.minimumCellY, cellY);
                activePatch.maximumCellY = std::max(activePatch.maximumCellY, cellY);
            }
            activePatch.maximumAddedHeightMeters =
                std::max(activePatch.maximumAddedHeightMeters, activePatch.columns.back().addedHeightMeters);

            if (activePatch.cellHashSlots.empty() ||
                activePatch.columns.size() * 2U >= activePatch.cellHashSlots.size()) {
                rebuildDepositedVoxelPatchHashTable(activePatch, activePatch.columns.size());
            } else {
                const std::size_t slotMask = activePatch.cellHashSlots.size() - 1U;
                std::size_t hashSlot = static_cast<std::size_t>(hashDepositedVoxelCoordinateKey(
                                           packDepositedVoxelCoordinateKey(cellX, cellY))) &
                                       slotMask;
                while (activePatch.cellHashSlots[hashSlot] != invalidDepositedVoxelColumnIndex) {
                    hashSlot = (hashSlot + 1U) & slotMask;
                }
                activePatch.cellHashSlots[hashSlot] = newColumnIndex;
            }

            const std::uint64_t blockKey = packDepositedVoxelCoordinateKey(computeDepositedVoxelBlockIndex(cellX),
                                                                           computeDepositedVoxelBlockIndex(cellY));
            if (std::ranges::find(activePatch.occupiedBlockKeys, blockKey) == activePatch.occupiedBlockKeys.end()) {
                activePatch.occupiedBlockKeys.push_back(blockKey);
            }
        }
    }

    if (historyLedger != nullptr && depositedVolumeCubicMeters > 0.0) {
        const simulation::history::HistoryEventRecord depositionEvent{
            .causeEventIdentifier = ejecta.causeHistoryEventIdentifier,
            .domainKind = domainKind,
            .eventKind = eventKind,
            .position =
                simulation::history::HistoryPosition{
                    .runIdentifier = runIdentifier,
                    .exactTimeSeconds = simulation::time::ExactSeconds{arrivalTimestamp.wholeSeconds},
                    .clockModeIdentifier = 1U,
                },
            .carrier =
                simulation::history::CarrierReference{
                    .carrierKind = simulation::history::CarrierKind::SurfaceTile,
                },
            .primaryQuantity = depositedVolumeCubicMeters,
            .secondaryQuantity = arrivalTemperatureKelvin,
            .payloadChannelIndex = targetPatchIndex,
        };
        if (const auto recorded = historyLedger->recordEvent(depositionEvent); recorded) {
            if (activePatch.historyEventIdentifier == simulation::history::invalidHistoryEventIdentifier) {
                activePatch.historyEventIdentifier = *recorded;
            }
            if (activePatch.causeEventIdentifier == simulation::history::invalidHistoryEventIdentifier) {
                activePatch.causeEventIdentifier = ejecta.causeHistoryEventIdentifier;
            }
        }
    }
    refreshDepositedVoxelPatchBounds(activePatch);
}

void commitLandedBallisticEjectaIntoLedger(LiveBolideCraterLedger& ledger, const ActiveBallisticEjectaVoxel& ejecta,
                                           double planetRadiusMeters,
                                           simulation::history::CausalHistoryLedger* historyLedger,
                                           std::uint64_t runIdentifier) {
    commitLandedVoxelIntoDepositedPatchChannel(ledger.depositedVoxelPatches, ejecta, planetRadiusMeters, historyLedger,
                                               runIdentifier, simulation::history::HistoryDomainKind::SurfaceBolides,
                                               simulation::history::HistoryEventKind::EjectaDeposition);
}

} // namespace derivean::engine::surfaceBolides
