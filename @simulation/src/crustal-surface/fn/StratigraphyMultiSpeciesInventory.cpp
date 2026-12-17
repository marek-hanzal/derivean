// Cohesive sparse CSR multi-species stratigraphy inventory owner (865 lines): O(1) slot lookup construction,
// exact multi-species readback, synchronized top-2 display summary updates, canonical sorted CSR merging, and scaling.
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <numeric>

namespace derivean::simulation::crustalSurface {
namespace {

template <typename PeekNextUpdate, typename AdvanceUpdate>
void mergeOrderedUpdateStream(StratigraphyLayerMultiSpeciesInventory& inventoryInOut, std::size_t expectedUpdateCount,
                              std::size_t expectedIncomingEntryCount, PeekNextUpdate&& peekNextUpdate,
                              AdvanceUpdate&& advanceUpdate) {
    if (expectedUpdateCount == 0U) {
        return;
    }

    StratigraphyLayerMultiSpeciesInventory merged{};
    const std::size_t existingCount = inventoryInOut.cellIndices.size();
    const std::size_t estimatedCellCapacity = existingCount + expectedUpdateCount;
    merged.cellIndices.reserve(estimatedCellCapacity);
    merged.entryOffsets.reserve(estimatedCellCapacity + 1U);
    merged.speciesEntries.reserve(inventoryInOut.speciesEntries.size() + expectedIncomingEntryCount);

    const auto appendExistingRun = [&](std::size_t runBegin, std::size_t runEnd) {
        if (runEnd <= runBegin) {
            return;
        }
        const std::uint32_t sourceEntryBegin = inventoryInOut.entryOffsets[runBegin];
        const std::uint32_t sourceEntryEnd = inventoryInOut.entryOffsets[runEnd];
        const std::size_t runLength = runEnd - runBegin;
        const std::size_t entryCount = static_cast<std::size_t>(sourceEntryEnd - sourceEntryBegin);
        if (entryCount == 0U) {
            return;
        }

        // Fast bulk path when every slot in the unchanged span is non-empty (invariant of all valid CSR inventories).
        const std::size_t outputCellStart = merged.cellIndices.size();
        const std::size_t outputEntryStart = merged.speciesEntries.size();
        merged.cellIndices.resize(outputCellStart + runLength);
        std::memcpy(merged.cellIndices.data() + outputCellStart, inventoryInOut.cellIndices.data() + runBegin,
                    runLength * sizeof(std::uint32_t));
        merged.entryOffsets.resize(outputCellStart + runLength);
        const std::ptrdiff_t offsetDelta =
            static_cast<std::ptrdiff_t>(outputEntryStart) - static_cast<std::ptrdiff_t>(sourceEntryBegin);
        const std::uint32_t* sourceOffsets = inventoryInOut.entryOffsets.data() + runBegin;
        std::uint32_t* destinationOffsets = merged.entryOffsets.data() + outputCellStart;
        for (std::size_t index = 0U; index < runLength; ++index) {
            destinationOffsets[index] =
                static_cast<std::uint32_t>(static_cast<std::ptrdiff_t>(sourceOffsets[index]) + offsetDelta);
        }
        merged.speciesEntries.resize(outputEntryStart + entryCount);
        std::memcpy(merged.speciesEntries.data() + outputEntryStart,
                    inventoryInOut.speciesEntries.data() + sourceEntryBegin,
                    entryCount * sizeof(StratigraphyLayerSpeciesEntry));
    };

    const auto appendUpdate = [&](const StratigraphyCellSpeciesUpdate& update) {
        if (update.entryCount < 2U) {
            return;
        }
        const std::size_t entryStart = merged.speciesEntries.size();
        merged.cellIndices.push_back(update.cellIndex);
        merged.entryOffsets.push_back(static_cast<std::uint32_t>(entryStart));
        merged.speciesEntries.resize(entryStart + update.entryCount);
        std::memcpy(merged.speciesEntries.data() + entryStart, update.entries.data(),
                    static_cast<std::size_t>(update.entryCount) * sizeof(StratigraphyLayerSpeciesEntry));
    };

    std::size_t existingCursor = 0U;
    for (;;) {
        const StratigraphyCellSpeciesUpdate* currentUpdate = peekNextUpdate();
        if (existingCursor >= existingCount && currentUpdate == nullptr) {
            break;
        }
        if (existingCursor < existingCount &&
            (currentUpdate == nullptr || inventoryInOut.cellIndices[existingCursor] < currentUpdate->cellIndex)) {
            std::size_t runEnd = existingCount;
            if (currentUpdate != nullptr) {
                const std::uint32_t targetCell = currentUpdate->cellIndex;
                constexpr std::size_t linearScanProbeLimit = 16U;
                const std::size_t linearEnd = std::min(existingCursor + linearScanProbeLimit, existingCount);
                runEnd = existingCursor + 1U;
                while (runEnd < linearEnd && inventoryInOut.cellIndices[runEnd] < targetCell) {
                    ++runEnd;
                }
                if (runEnd == linearEnd && runEnd < existingCount && inventoryInOut.cellIndices[runEnd] < targetCell) {
                    const auto lowerBound =
                        std::lower_bound(inventoryInOut.cellIndices.begin() + static_cast<std::ptrdiff_t>(runEnd),
                                         inventoryInOut.cellIndices.end(), targetCell);
                    runEnd = static_cast<std::size_t>(lowerBound - inventoryInOut.cellIndices.begin());
                }
            }
            appendExistingRun(existingCursor, runEnd);
            existingCursor = runEnd;
        } else if (currentUpdate != nullptr &&
                   (existingCursor >= existingCount ||
                    currentUpdate->cellIndex < inventoryInOut.cellIndices[existingCursor])) {
            appendUpdate(*currentUpdate);
            advanceUpdate();
        } else if (currentUpdate != nullptr) {
            appendUpdate(*currentUpdate);
            advanceUpdate();
            ++existingCursor;
        }
    }

    if (!merged.cellIndices.empty()) {
        merged.entryOffsets.push_back(static_cast<std::uint32_t>(merged.speciesEntries.size()));
    }
    inventoryInOut = std::move(merged);
}

template <typename AccessUpdate>
void mergeIndexedSortedUpdates(StratigraphyLayerMultiSpeciesInventory& inventoryInOut, std::size_t updateCount,
                               AccessUpdate&& accessUpdate) {
    std::size_t incomingEntryCount = 0U;
    for (std::size_t index = 0U; index < updateCount; ++index) {
        const auto& update = accessUpdate(index);
        if (update.entryCount >= 2U) {
            incomingEntryCount += update.entryCount;
        }
    }
    std::size_t updateCursor = 0U;
    const auto peekNext = [&]() noexcept -> const StratigraphyCellSpeciesUpdate* {
        if (updateCursor >= updateCount) {
            return nullptr;
        }
        while (updateCursor + 1U < updateCount &&
               accessUpdate(updateCursor + 1U).cellIndex == accessUpdate(updateCursor).cellIndex) {
            ++updateCursor;
        }
        return &accessUpdate(updateCursor);
    };
    const auto advance = [&]() noexcept {
        ++updateCursor;
    };
    mergeOrderedUpdateStream(inventoryInOut, updateCount, incomingEntryCount, peekNext, advance);
}

void mergeSortedUpdatesIntoInventory(StratigraphyLayerMultiSpeciesInventory& inventoryInOut,
                                     std::span<const StratigraphyCellSpeciesUpdate> sortedUpdates) {
    mergeIndexedSortedUpdates(inventoryInOut, sortedUpdates.size(),
                              [&](std::size_t index) noexcept -> const StratigraphyCellSpeciesUpdate& {
                                  return sortedUpdates[index];
                              });
}

} // namespace

std::vector<std::uint32_t> buildLayerMultiSpeciesSlotLookup(const StratigraphyLayerMultiSpeciesInventory& inventory,
                                                            std::uint32_t cellCount) {
    std::vector<std::uint32_t> lookup;
    populateLayerMultiSpeciesSlotLookup(inventory, cellCount, lookup, nullptr);
    return lookup;
}

void populateLayerMultiSpeciesSlotLookup(const StratigraphyLayerMultiSpeciesInventory& inventory,
                                         std::uint32_t cellCount, std::vector<std::uint32_t>& lookupInOut,
                                         core::WorkQueue* workQueue) {
    if (inventory.cellIndices.empty()) {
        lookupInOut.clear();
        return;
    }
    lookupInOut.resize(cellCount);
    const std::size_t populatedCount = inventory.cellIndices.size();
    constexpr std::size_t fillChunkSize = 16384U;
    if (workQueue != nullptr && cellCount >= 2U * fillChunkSize) {
        const std::size_t chunkCount = (static_cast<std::size_t>(cellCount) + fillChunkSize - 1U) / fillChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * fillChunkSize;
            const std::size_t end = std::min(begin + fillChunkSize, static_cast<std::size_t>(cellCount));
            std::fill(lookupInOut.begin() + static_cast<std::ptrdiff_t>(begin),
                      lookupInOut.begin() + static_cast<std::ptrdiff_t>(end), invalidStratigraphyInventorySlot);
        });
        if (populatedCount >= 2U * fillChunkSize) {
            const std::size_t scatterChunks = (populatedCount + fillChunkSize - 1U) / fillChunkSize;
            workQueue->runBatch(scatterChunks, [&](std::size_t chunkIndex) noexcept {
                const std::size_t begin = chunkIndex * fillChunkSize;
                const std::size_t end = std::min(begin + fillChunkSize, populatedCount);
                for (std::size_t slot = begin; slot < end; ++slot) {
                    const std::uint32_t cellIndex = inventory.cellIndices[slot];
                    if (cellIndex < cellCount) {
                        lookupInOut[cellIndex] = static_cast<std::uint32_t>(slot);
                    }
                }
            });
            return;
        }
    } else {
        std::fill(lookupInOut.begin(), lookupInOut.end(), invalidStratigraphyInventorySlot);
    }
    for (std::size_t slot = 0U; slot < populatedCount; ++slot) {
        const std::uint32_t cellIndex = inventory.cellIndices[slot];
        if (cellIndex < cellCount) {
            lookupInOut[cellIndex] = static_cast<std::uint32_t>(slot);
        }
    }
}

namespace {
std::uint32_t writeTopTwoLayerSummary(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                                      std::span<SpeciesThicknessContribution> sortedEntries) noexcept {
    std::uint32_t positiveCount = 0U;
    double totalThickness = 0.0;
    for (std::size_t index = 0U; index < sortedEntries.size(); ++index) {
        const float storedThickness = static_cast<float>(sortedEntries[index].thicknessMeters);
        if (storedThickness > 0.0F && std::isfinite(storedThickness)) {
            sortedEntries[positiveCount++] = sortedEntries[index];
            totalThickness += sortedEntries[index].thicknessMeters;
        }
    }
    if (positiveCount == 0U || !(totalThickness > 0.0)) {
        state.layerThicknessMeters[layerIndex][cellIndex] = 0.0F;
        state.layerSecondarySpeciesKeys[layerIndex][cellIndex] = 0U;
        state.layerSecondaryFractionBytes[layerIndex][cellIndex] = 0U;
        return 0U;
    }

    std::uint32_t bestPrimary = 0U;
    std::uint32_t bestSecondary = positiveCount;
    for (std::uint32_t index = 1U; index < positiveCount; ++index) {
        if (sortedEntries[index].thicknessMeters > sortedEntries[bestPrimary].thicknessMeters ||
            (sortedEntries[index].thicknessMeters == sortedEntries[bestPrimary].thicknessMeters &&
             sortedEntries[index].speciesKey < sortedEntries[bestPrimary].speciesKey)) {
            bestPrimary = index;
        }
    }
    for (std::uint32_t index = 0U; index < positiveCount; ++index) {
        if (index == bestPrimary) {
            continue;
        }
        if (bestSecondary == positiveCount ||
            sortedEntries[index].thicknessMeters > sortedEntries[bestSecondary].thicknessMeters ||
            (sortedEntries[index].thicknessMeters == sortedEntries[bestSecondary].thicknessMeters &&
             sortedEntries[index].speciesKey < sortedEntries[bestSecondary].speciesKey)) {
            bestSecondary = index;
        }
    }

    state.layerThicknessMeters[layerIndex][cellIndex] = static_cast<float>(totalThickness);
    state.layerPrimarySpeciesKeys[layerIndex][cellIndex] = sortedEntries[bestPrimary].speciesKey;
    if (bestSecondary < positiveCount && sortedEntries[bestSecondary].thicknessMeters > 0.0) {
        const double combinedTopTwo =
            sortedEntries[bestPrimary].thicknessMeters + sortedEntries[bestSecondary].thicknessMeters;
        const double secondaryFraction =
            combinedTopTwo > 0.0 ? std::clamp(sortedEntries[bestSecondary].thicknessMeters / combinedTopTwo, 0.0, 0.5)
                                 : 0.0;
        const std::uint8_t quantized =
            static_cast<std::uint8_t>(std::clamp<long>(std::lround(secondaryFraction * 255.0), 0L, 127L));
        state.layerSecondarySpeciesKeys[layerIndex][cellIndex] =
            quantized > 0U ? sortedEntries[bestSecondary].speciesKey : 0U;
        state.layerSecondaryFractionBytes[layerIndex][cellIndex] = quantized;
    } else {
        state.layerSecondarySpeciesKeys[layerIndex][cellIndex] = 0U;
        state.layerSecondaryFractionBytes[layerIndex][cellIndex] = 0U;
    }
    return positiveCount;
}
} // namespace

void commitSortedUniqueLayerSpeciesToChunk(CrustalSurfaceState& state, std::uint32_t layerIndex,
                                           std::uint32_t cellIndex,
                                           std::span<const SpeciesThicknessContribution> sortedUniqueContributions,
                                           StratigraphyChunkInventory& chunkOut) {
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> entries{};
    const std::size_t inputCount = std::min<std::size_t>(sortedUniqueContributions.size(), maximumIndexedSpeciesKey);
    for (std::size_t index = 0U; index < inputCount; ++index) {
        entries[index] = sortedUniqueContributions[index];
    }
    const std::uint32_t positiveCount =
        writeTopTwoLayerSummary(state, layerIndex, cellIndex, std::span{entries.data(), inputCount});
    if (positiveCount >= 2U) {
        chunkOut.cellIndices.push_back(cellIndex);
        chunkOut.entryCounts.push_back(positiveCount);
        for (std::uint32_t index = 0U; index < positiveCount; ++index) {
            chunkOut.speciesEntries.push_back(StratigraphyLayerSpeciesEntry{
                .speciesKey = entries[index].speciesKey,
                .thicknessMeters = static_cast<float>(entries[index].thicknessMeters),
            });
        }
    }
}

void preservePriorInventorySlotToChunk(const StratigraphyLayerMultiSpeciesInventory& inventory, std::uint32_t cellIndex,
                                       std::uint32_t priorSlot, StratigraphyChunkInventory& chunkOut) {
    if (priorSlot == invalidStratigraphyInventorySlot || priorSlot + 1U >= inventory.entryOffsets.size()) {
        return;
    }
    const std::uint32_t beginOffset = inventory.entryOffsets[priorSlot];
    const std::uint32_t endOffset = inventory.entryOffsets[priorSlot + 1U];
    if (endOffset <= beginOffset) {
        return;
    }
    const std::size_t entryCount = static_cast<std::size_t>(endOffset - beginOffset);
    const std::size_t destinationStart = chunkOut.speciesEntries.size();
    chunkOut.cellIndices.push_back(cellIndex);
    chunkOut.entryCounts.push_back(static_cast<std::uint32_t>(entryCount));
    chunkOut.speciesEntries.resize(destinationStart + entryCount);
    std::memcpy(chunkOut.speciesEntries.data() + destinationStart, inventory.speciesEntries.data() + beginOffset,
                entryCount * sizeof(StratigraphyLayerSpeciesEntry));
}

void assembleStratigraphyChunkInventories(StratigraphyLayerMultiSpeciesInventory& inventoryInOut,
                                          std::span<const StratigraphyChunkInventory> chunkInventories,
                                          core::WorkQueue* workQueue) {
    const std::size_t chunkCount = chunkInventories.size();
    std::vector<std::size_t> cellOffsets(chunkCount + 1U, 0U);
    std::vector<std::size_t> entryOffsets(chunkCount + 1U, 0U);
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        cellOffsets[chunkIndex + 1U] = cellOffsets[chunkIndex] + chunkInventories[chunkIndex].cellIndices.size();
        entryOffsets[chunkIndex + 1U] = entryOffsets[chunkIndex] + chunkInventories[chunkIndex].speciesEntries.size();
    }
    const std::size_t totalCells = cellOffsets.back();
    const std::size_t totalEntries = entryOffsets.back();
    if (totalCells == 0U) {
        inventoryInOut.cellIndices.clear();
        inventoryInOut.entryOffsets.clear();
        inventoryInOut.speciesEntries.clear();
        return;
    }

    inventoryInOut.cellIndices.resize(totalCells);
    inventoryInOut.entryOffsets.resize(totalCells + 1U);
    inventoryInOut.speciesEntries.resize(totalEntries);
    inventoryInOut.entryOffsets[totalCells] = static_cast<std::uint32_t>(totalEntries);

    const auto copyChunk = [&](std::size_t chunkIndex) noexcept {
        const auto& chunk = chunkInventories[chunkIndex];
        const std::size_t chunkCells = chunk.cellIndices.size();
        if (chunkCells == 0U) {
            return;
        }
        const std::size_t cellDestination = cellOffsets[chunkIndex];
        const std::size_t entryDestination = entryOffsets[chunkIndex];
        std::memcpy(inventoryInOut.cellIndices.data() + cellDestination, chunk.cellIndices.data(),
                    chunkCells * sizeof(std::uint32_t));
        std::memcpy(inventoryInOut.speciesEntries.data() + entryDestination, chunk.speciesEntries.data(),
                    chunk.speciesEntries.size() * sizeof(StratigraphyLayerSpeciesEntry));
        std::uint32_t runningOffset = static_cast<std::uint32_t>(entryDestination);
        for (std::size_t localIndex = 0U; localIndex < chunkCells; ++localIndex) {
            inventoryInOut.entryOffsets[cellDestination + localIndex] = runningOffset;
            runningOffset += chunk.entryCounts[localIndex];
        }
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, copyChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            copyChunk(chunkIndex);
        }
    }
}

std::uint32_t findLayerMultiSpeciesSlot(const StratigraphyLayerMultiSpeciesInventory& inventory,
                                        std::uint32_t cellIndex) noexcept {
    if (inventory.cellIndices.empty()) {
        return invalidStratigraphyInventorySlot;
    }
    const auto iterator = std::ranges::lower_bound(inventory.cellIndices, cellIndex);
    if (iterator == inventory.cellIndices.end() || *iterator != cellIndex) {
        return invalidStratigraphyInventorySlot;
    }
    return static_cast<std::uint32_t>(iterator - inventory.cellIndices.begin());
}

std::uint32_t readLayerSpeciesThicknesses(const CrustalSurfaceState& state, std::uint32_t layerIndex,
                                          std::uint32_t cellIndex, std::span<SpeciesThicknessContribution> entriesOut,
                                          std::uint32_t knownInventorySlot, bool useKnownSlot) noexcept {
    if (entriesOut.empty() || layerIndex >= crustalStratigraphyLayerCount ||
        cellIndex >= state.layerThicknessMeters[layerIndex].size()) {
        return 0U;
    }
    const double totalThickness = std::max(static_cast<double>(state.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
    if (!(totalThickness > 0.0)) {
        return 0U;
    }

    const auto& inventory = state.layerMultiSpeciesInventories[layerIndex];
    const std::uint32_t slot = useKnownSlot ? knownInventorySlot : findLayerMultiSpeciesSlot(inventory, cellIndex);
    if (slot != invalidStratigraphyInventorySlot && slot + 1U < inventory.entryOffsets.size()) {
        const std::uint32_t beginOffset = inventory.entryOffsets[slot];
        const std::uint32_t endOffset = inventory.entryOffsets[slot + 1U];
        std::uint32_t count = 0U;
        double sumThickness = 0.0;
        for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset && count < entriesOut.size();
             ++entryIndex) {
            const auto& entry = inventory.speciesEntries[entryIndex];
            const double thickness = std::max(static_cast<double>(entry.thicknessMeters), 0.0);
            if (entry.speciesKey != 0U && thickness > 0.0) {
                entriesOut[count++] = SpeciesThicknessContribution{
                    .speciesKey = entry.speciesKey,
                    .thicknessMeters = thickness,
                };
                sumThickness += thickness;
            }
        }
        if (count > 0U && sumThickness > 0.0) {
            // Preserve exact per-species thicknesses when synchronized with layerThicknessMeters,
            // while scaling proportionally if an external caller modified layerThicknessMeters directly.
            if (std::abs(sumThickness - totalThickness) > 1.0e-5 * std::max(totalThickness, 1.0e-12)) {
                const double scaleFactor = totalThickness / sumThickness;
                for (std::uint32_t index = 0U; index < count; ++index) {
                    entriesOut[index].thicknessMeters *= scaleFactor;
                }
            }
            return count;
        }
    }

    const std::uint8_t primaryKey = state.layerPrimarySpeciesKeys[layerIndex][cellIndex];
    const std::uint8_t secondaryKey = state.layerSecondarySpeciesKeys[layerIndex][cellIndex];
    const double secondaryFraction =
        static_cast<double>(state.layerSecondaryFractionBytes[layerIndex][cellIndex]) / 255.0;
    std::uint32_t count = 0U;
    if (secondaryKey != 0U && secondaryKey != primaryKey && secondaryFraction > 0.0 && entriesOut.size() >= 2U) {
        const double primaryThickness = totalThickness * (1.0 - secondaryFraction);
        const double secondaryThickness = totalThickness * secondaryFraction;
        if (primaryKey != 0U && primaryThickness > 0.0) {
            entriesOut[count++] = SpeciesThicknessContribution{
                .speciesKey = primaryKey,
                .thicknessMeters = primaryThickness,
            };
        }
        if (secondaryThickness > 0.0) {
            entriesOut[count++] = SpeciesThicknessContribution{
                .speciesKey = secondaryKey,
                .thicknessMeters = secondaryThickness,
            };
        }
        if (count == 2U && entriesOut[1].speciesKey < entriesOut[0].speciesKey) {
            std::swap(entriesOut[0], entriesOut[1]);
        }
        return count;
    }
    if (primaryKey != 0U) {
        entriesOut[0] = SpeciesThicknessContribution{
            .speciesKey = primaryKey,
            .thicknessMeters = totalThickness,
        };
        return 1U;
    }
    return 0U;
}

void commitLayerSpeciesComposition(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                                   std::span<const SpeciesThicknessContribution> resolvedContributions,
                                   std::vector<StratigraphyCellSpeciesUpdate>& updatesOut,
                                   bool cellPreviouslyInInventory) {
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> merged{};
    std::uint32_t entryCount = 0U;
    for (const auto& entry : resolvedContributions) {
        if (entry.speciesKey == 0U || !(entry.thicknessMeters > 0.0) || !std::isfinite(entry.thicknessMeters)) {
            continue;
        }
        bool found = false;
        for (std::uint32_t index = 0U; index < entryCount; ++index) {
            if (merged[index].speciesKey == entry.speciesKey) {
                merged[index].thicknessMeters += entry.thicknessMeters;
                found = true;
                break;
            }
        }
        if (!found && entryCount < maximumIndexedSpeciesKey) {
            merged[entryCount++] = entry;
        }
    }

    std::sort(merged.begin(), merged.begin() + entryCount,
              [](const SpeciesThicknessContribution& left, const SpeciesThicknessContribution& right) noexcept {
                  return left.speciesKey < right.speciesKey;
              });
    const std::uint32_t positiveCount =
        writeTopTwoLayerSummary(state, layerIndex, cellIndex, std::span{merged.data(), entryCount});
    if (positiveCount == 0U) {
        if (cellPreviouslyInInventory) {
            updatesOut.push_back(StratigraphyCellSpeciesUpdate{.cellIndex = cellIndex, .entryCount = 0U});
        }
        return;
    }

    if (positiveCount >= 2U) {
        StratigraphyCellSpeciesUpdate update{
            .cellIndex = cellIndex,
            .entryCount = static_cast<std::uint8_t>(positiveCount),
        };
        for (std::uint32_t index = 0U; index < positiveCount; ++index) {
            update.entries[index] = StratigraphyLayerSpeciesEntry{
                .speciesKey = merged[index].speciesKey,
                .thicknessMeters = static_cast<float>(merged[index].thicknessMeters),
            };
        }
        updatesOut.push_back(update);
    } else if (cellPreviouslyInInventory) {
        updatesOut.push_back(StratigraphyCellSpeciesUpdate{.cellIndex = cellIndex, .entryCount = 0U});
    }
}

std::uint32_t mergeExistingAndIncomingSpeciesContributions(
    std::span<SpeciesThicknessContribution> existingInOut, std::uint32_t existingCount, std::uint8_t fallbackPrimaryKey,
    double existingThicknessMeters, std::span<const SpeciesThicknessContribution> incomingContributions) noexcept {
    std::uint32_t combinedCount = existingCount;
    const double safeExisting = std::max(existingThicknessMeters, 0.0);
    if (safeExisting > 0.0) {
        double readSum = 0.0;
        for (std::uint32_t index = 0U; index < combinedCount; ++index) {
            readSum += existingInOut[index].thicknessMeters;
        }
        if (readSum > 0.0) {
            if (std::abs(readSum - safeExisting) > 1.0e-5 * std::max(safeExisting, 1.0e-12)) {
                const double scaleFactor = safeExisting / readSum;
                for (std::uint32_t index = 0U; index < combinedCount; ++index) {
                    existingInOut[index].thicknessMeters *= scaleFactor;
                }
            }
        } else if (fallbackPrimaryKey != 0U && !existingInOut.empty()) {
            existingInOut[0U] =
                SpeciesThicknessContribution{.speciesKey = fallbackPrimaryKey, .thicknessMeters = safeExisting};
            combinedCount = 1U;
        }
    } else {
        combinedCount = 0U;
    }

    const auto maximumEntries = static_cast<std::uint32_t>(existingInOut.size());
    for (const auto& entry : incomingContributions) {
        if (entry.speciesKey == 0U || !(entry.thicknessMeters > 0.0) || !std::isfinite(entry.thicknessMeters)) {
            continue;
        }
        bool merged = false;
        for (std::uint32_t index = 0U; index < combinedCount; ++index) {
            if (existingInOut[index].speciesKey == entry.speciesKey) {
                existingInOut[index].thicknessMeters += entry.thicknessMeters;
                merged = true;
                break;
            }
        }
        if (!merged && combinedCount < maximumEntries) {
            existingInOut[combinedCount++] = entry;
        }
    }
    return combinedCount;
}

namespace {
std::uint32_t readAndMergeLayerSpeciesContributions(
    const CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex, double existingThicknessMeters,
    std::span<const SpeciesThicknessContribution> incomingContributions, std::uint32_t slot,
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey>& combinedOut) noexcept {
    const std::uint32_t existingCount =
        (existingThicknessMeters > 0.0)
            ? readLayerSpeciesThicknesses(state, layerIndex, cellIndex, combinedOut, slot, true)
            : 0U;
    return mergeExistingAndIncomingSpeciesContributions(combinedOut, existingCount,
                                                        state.layerPrimarySpeciesKeys[layerIndex][cellIndex],
                                                        existingThicknessMeters, incomingContributions);
}
} // namespace

void mixLayerMultiSpeciesCompositionIntoBuffer(CrustalSurfaceState& state, std::uint32_t layerIndex,
                                               std::uint32_t cellIndex, double existingThicknessMeters,
                                               std::span<const SpeciesThicknessContribution> incomingContributions,
                                               std::vector<StratigraphyCellSpeciesUpdate>& updatesOut,
                                               std::uint32_t knownInventorySlot, bool useKnownSlot) {
    const std::uint32_t slot =
        useKnownSlot ? knownInventorySlot
                     : findLayerMultiSpeciesSlot(state.layerMultiSpeciesInventories[layerIndex], cellIndex);
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> combined{};
    const std::uint32_t combinedCount = readAndMergeLayerSpeciesContributions(
        state, layerIndex, cellIndex, existingThicknessMeters, incomingContributions, slot, combined);
    commitLayerSpeciesComposition(state, layerIndex, cellIndex,
                                  std::span<const SpeciesThicknessContribution>(combined.data(), combinedCount),
                                  updatesOut, slot != invalidStratigraphyInventorySlot);
}

void mixLayerMultiSpeciesCompositionIntoChunk(CrustalSurfaceState& state, std::uint32_t layerIndex,
                                              std::uint32_t cellIndex, double existingThicknessMeters,
                                              std::span<const SpeciesThicknessContribution> incomingContributions,
                                              StratigraphyChunkInventory& chunkOut, std::uint32_t knownInventorySlot,
                                              bool useKnownSlot) {
    const std::uint32_t slot =
        useKnownSlot ? knownInventorySlot
                     : findLayerMultiSpeciesSlot(state.layerMultiSpeciesInventories[layerIndex], cellIndex);
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> combined{};
    const std::uint32_t combinedCount = readAndMergeLayerSpeciesContributions(
        state, layerIndex, cellIndex, existingThicknessMeters, incomingContributions, slot, combined);
    std::sort(combined.begin(), combined.begin() + combinedCount,
              [](const SpeciesThicknessContribution& left, const SpeciesThicknessContribution& right) noexcept {
                  return left.speciesKey < right.speciesKey;
              });
    commitSortedUniqueLayerSpeciesToChunk(state, layerIndex, cellIndex,
                                          std::span<const SpeciesThicknessContribution>(combined.data(), combinedCount),
                                          chunkOut);
}

void applyStratigraphyMultiSpeciesUpdates(StratigraphyLayerMultiSpeciesInventory& inventoryInOut,
                                          std::span<const std::vector<StratigraphyCellSpeciesUpdate>> chunkUpdates) {
    std::size_t totalUpdateCount = 0U;
    std::size_t incomingEntryCount = 0U;
    bool isAlreadySorted = true;
    bool hasDuplicateCells = false;
    std::uint32_t previousCell = 0U;
    bool hasPrevious = false;
    for (const auto& chunk : chunkUpdates) {
        totalUpdateCount += chunk.size();
        for (const auto& update : chunk) {
            if (update.entryCount >= 2U) {
                incomingEntryCount += update.entryCount;
            }
            if (hasPrevious) {
                if (update.cellIndex < previousCell) {
                    isAlreadySorted = false;
                } else if (update.cellIndex == previousCell) {
                    hasDuplicateCells = true;
                }
            }
            previousCell = update.cellIndex;
            hasPrevious = true;
        }
    }
    if (totalUpdateCount == 0U) {
        return;
    }

    if (isAlreadySorted) {
        // Stream directly across already-sorted chunks without copying up to 43 MB into a flat staging vector.
        std::size_t chunkCursor = 0U;
        std::size_t itemCursor = 0U;
        const auto advanceToNextChunkUpdate = [&]() noexcept {
            while (chunkCursor < chunkUpdates.size() && itemCursor >= chunkUpdates[chunkCursor].size()) {
                ++chunkCursor;
                itemCursor = 0U;
            }
        };
        advanceToNextChunkUpdate();
        const auto advance = [&]() noexcept {
            ++itemCursor;
            advanceToNextChunkUpdate();
        };
        if (!hasDuplicateCells) {
            const auto peekUnique = [&]() noexcept -> const StratigraphyCellSpeciesUpdate* {
                return chunkCursor < chunkUpdates.size() ? &chunkUpdates[chunkCursor][itemCursor] : nullptr;
            };
            mergeOrderedUpdateStream(inventoryInOut, totalUpdateCount, incomingEntryCount, peekUnique, advance);
            return;
        }
        const auto peekDeduplicated = [&]() noexcept -> const StratigraphyCellSpeciesUpdate* {
            if (chunkCursor >= chunkUpdates.size()) {
                return nullptr;
            }
            const std::uint32_t targetCell = chunkUpdates[chunkCursor][itemCursor].cellIndex;
            while (true) {
                std::size_t nextChunk = chunkCursor;
                std::size_t nextItem = itemCursor + 1U;
                while (nextChunk < chunkUpdates.size() && nextItem >= chunkUpdates[nextChunk].size()) {
                    ++nextChunk;
                    nextItem = 0U;
                }
                if (nextChunk >= chunkUpdates.size() || chunkUpdates[nextChunk][nextItem].cellIndex != targetCell) {
                    break;
                }
                chunkCursor = nextChunk;
                itemCursor = nextItem;
            }
            return &chunkUpdates[chunkCursor][itemCursor];
        };
        mergeOrderedUpdateStream(inventoryInOut, totalUpdateCount, incomingEntryCount, peekDeduplicated, advance);
        return;
    }

    std::vector<StratigraphyCellSpeciesUpdate> flatUpdates;
    flatUpdates.reserve(totalUpdateCount);
    for (const auto& chunk : chunkUpdates) {
        flatUpdates.insert(flatUpdates.end(), chunk.begin(), chunk.end());
    }
    std::ranges::stable_sort(flatUpdates, [](const StratigraphyCellSpeciesUpdate& left,
                                             const StratigraphyCellSpeciesUpdate& right) noexcept {
        return left.cellIndex < right.cellIndex;
    });
    mergeSortedUpdatesIntoInventory(inventoryInOut, flatUpdates);
}

void applyStratigraphyMultiSpeciesUpdates(StratigraphyLayerMultiSpeciesInventory& inventoryInOut,
                                          std::span<const StratigraphyCellSpeciesUpdate> updates) {
    if (updates.empty()) {
        return;
    }
    bool isAlreadySorted = true;
    for (std::size_t index = 1U; index < updates.size(); ++index) {
        if (updates[index].cellIndex < updates[index - 1U].cellIndex) {
            isAlreadySorted = false;
            break;
        }
    }
    if (isAlreadySorted) {
        mergeSortedUpdatesIntoInventory(inventoryInOut, updates);
        return;
    }
    // Sort 4-byte indices instead of copying and sorting 264-byte StratigraphyCellSpeciesUpdate structs.
    std::vector<std::uint32_t> sortedOrder(updates.size());
    std::iota(sortedOrder.begin(), sortedOrder.end(), 0U);
    std::ranges::stable_sort(sortedOrder, [&](std::uint32_t leftIndex, std::uint32_t rightIndex) noexcept {
        return updates[leftIndex].cellIndex < updates[rightIndex].cellIndex;
    });
    mergeIndexedSortedUpdates(inventoryInOut, sortedOrder.size(),
                              [&](std::size_t index) noexcept -> const StratigraphyCellSpeciesUpdate& {
                                  return updates[sortedOrder[index]];
                              });
}

void scaleLayerMultiSpeciesCells(CrustalSurfaceState& state, std::uint32_t layerIndex,
                                 std::span<const std::uint32_t> cellIndices,
                                 std::span<const double> retentionFactorsByCell) {
    if (cellIndices.empty() || layerIndex >= crustalStratigraphyLayerCount) {
        return;
    }
    const auto slotLookup =
        buildLayerMultiSpeciesSlotLookup(state.layerMultiSpeciesInventories[layerIndex], state.cellCount);
    std::vector<StratigraphyCellSpeciesUpdate> updates;
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> cellSpecies{};
    for (const std::uint32_t cellIndex : cellIndices) {
        const double factor = std::max(retentionFactorsByCell[cellIndex], 0.0);
        const std::uint32_t slot = slotLookup.empty() ? invalidStratigraphyInventorySlot : slotLookup[cellIndex];
        if (slot != invalidStratigraphyInventorySlot) {
            const std::uint32_t count =
                readLayerSpeciesThicknesses(state, layerIndex, cellIndex, cellSpecies, slot, true);
            for (std::uint32_t index = 0U; index < count; ++index) {
                cellSpecies[index].thicknessMeters *= factor;
            }
            commitLayerSpeciesComposition(state, layerIndex, cellIndex,
                                          std::span<const SpeciesThicknessContribution>(cellSpecies.data(), count),
                                          updates, true);
        } else {
            const double priorThickness =
                std::max(static_cast<double>(state.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
            state.layerThicknessMeters[layerIndex][cellIndex] = static_cast<float>(priorThickness * factor);
        }
    }
    applyStratigraphyMultiSpeciesUpdates(state.layerMultiSpeciesInventories[layerIndex], updates);
}

void captureStratigraphyLayerSnapshot(CrustalSurfaceState& stateInOut, std::uint32_t layerIndex,
                                      StratigraphyLayerSnapshot& snapshotOut, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = stateInOut.cellCount;
    snapshotOut.priorThicknessMeters.resize(cellCount);
    snapshotOut.priorPrimarySpeciesKeys.resize(cellCount);
    snapshotOut.priorSecondarySpeciesKeys.resize(cellCount);
    snapshotOut.priorSecondaryFractionBytes.resize(cellCount);

    constexpr std::size_t snapshotChunkSize = 4096U;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + snapshotChunkSize - 1U) / snapshotChunkSize);
    const auto copyChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * snapshotChunkSize;
        const std::size_t endCell = std::min(beginCell + snapshotChunkSize, static_cast<std::size_t>(cellCount));
        const std::size_t spanCount = endCell - beginCell;
        std::memcpy(snapshotOut.priorThicknessMeters.data() + beginCell,
                    stateInOut.layerThicknessMeters[layerIndex].data() + beginCell, spanCount * sizeof(float));
        std::memcpy(snapshotOut.priorPrimarySpeciesKeys.data() + beginCell,
                    stateInOut.layerPrimarySpeciesKeys[layerIndex].data() + beginCell,
                    spanCount * sizeof(std::uint8_t));
        std::memcpy(snapshotOut.priorSecondarySpeciesKeys.data() + beginCell,
                    stateInOut.layerSecondarySpeciesKeys[layerIndex].data() + beginCell,
                    spanCount * sizeof(std::uint8_t));
        std::memcpy(snapshotOut.priorSecondaryFractionBytes.data() + beginCell,
                    stateInOut.layerSecondaryFractionBytes[layerIndex].data() + beginCell,
                    spanCount * sizeof(std::uint8_t));
    };
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, copyChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            copyChunk(chunkIndex);
        }
    }
    std::swap(snapshotOut.priorInventory, stateInOut.layerMultiSpeciesInventories[layerIndex]);
    populateLayerMultiSpeciesSlotLookup(snapshotOut.priorInventory, cellCount, snapshotOut.priorInventorySlots,
                                        workQueue);
}

void accumulateSnapshotLayerSpecies(const StratigraphyLayerSnapshot& snapshot, std::uint32_t sourceCellIndex,
                                    double totalSourceThicknessMeters, double transferredThicknessMeters,
                                    std::array<double, maximumIndexedSpeciesKey>& speciesThicknessByKey,
                                    std::uint32_t& activeSpeciesMaskInOut) noexcept {
    if (!(totalSourceThicknessMeters > 0.0) || !(transferredThicknessMeters > 0.0)) {
        return;
    }
    const auto addSpecies = [&](std::uint8_t key, double amount) noexcept {
        const std::uint32_t bit = std::uint32_t{1U} << key;
        if ((activeSpeciesMaskInOut & bit) == 0U) {
            activeSpeciesMaskInOut |= bit;
            speciesThicknessByKey[key] = amount;
        } else {
            speciesThicknessByKey[key] += amount;
        }
    };
    const std::uint32_t slot = snapshot.priorInventorySlots.empty() ? invalidStratigraphyInventorySlot
                                                                    : snapshot.priorInventorySlots[sourceCellIndex];
    if (slot != invalidStratigraphyInventorySlot && slot + 1U < snapshot.priorInventory.entryOffsets.size()) {
        const std::uint32_t beginOffset = snapshot.priorInventory.entryOffsets[slot];
        const std::uint32_t endOffset = snapshot.priorInventory.entryOffsets[slot + 1U];
        double inventorySum = 0.0;
        for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
            const auto& entry = snapshot.priorInventory.speciesEntries[entryIndex];
            if (entry.speciesKey > 0U && entry.speciesKey < maximumIndexedSpeciesKey && entry.thicknessMeters > 0.0F) {
                inventorySum += static_cast<double>(entry.thicknessMeters);
            }
        }
        if (inventorySum > 0.0) {
            const double scale = transferredThicknessMeters / inventorySum;
            for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
                const auto& entry = snapshot.priorInventory.speciesEntries[entryIndex];
                if (entry.speciesKey > 0U && entry.speciesKey < maximumIndexedSpeciesKey &&
                    entry.thicknessMeters > 0.0F) {
                    addSpecies(entry.speciesKey, static_cast<double>(entry.thicknessMeters) * scale);
                }
            }
            return;
        }
    }

    const std::uint8_t primaryKey = snapshot.priorPrimarySpeciesKeys[sourceCellIndex];
    const std::uint8_t secondaryKey = snapshot.priorSecondarySpeciesKeys[sourceCellIndex];
    const double secondaryFraction = static_cast<double>(snapshot.priorSecondaryFractionBytes[sourceCellIndex]) / 255.0;
    if (secondaryKey > 0U && secondaryKey < maximumIndexedSpeciesKey && secondaryKey != primaryKey &&
        secondaryFraction > 0.0) {
        if (primaryKey > 0U && primaryKey < maximumIndexedSpeciesKey) {
            addSpecies(primaryKey, transferredThicknessMeters * (1.0 - secondaryFraction));
        }
        addSpecies(secondaryKey, transferredThicknessMeters * secondaryFraction);
    } else if (primaryKey > 0U && primaryKey < maximumIndexedSpeciesKey) {
        addSpecies(primaryKey, transferredThicknessMeters);
    }
}

void commitActiveSpeciesMaskToChunk(CrustalSurfaceState& stateInOut, std::uint32_t layerIndex, std::uint32_t cellIndex,
                                    const std::array<double, maximumIndexedSpeciesKey>& speciesThicknessByKey,
                                    std::uint32_t activeSpeciesMask, StratigraphyChunkInventory& chunkOut) {
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> resolvedSpecies{};
    std::uint32_t speciesCount = 0U;
    std::uint32_t remainingMask = activeSpeciesMask;
    while (remainingMask != 0U) {
        const auto speciesKey = static_cast<std::uint32_t>(std::countr_zero(remainingMask));
        remainingMask &= remainingMask - 1U;
        if (speciesKey > 0U && speciesThicknessByKey[speciesKey] > 0.0) {
            resolvedSpecies[speciesCount++] = SpeciesThicknessContribution{
                .speciesKey = static_cast<std::uint8_t>(speciesKey),
                .thicknessMeters = speciesThicknessByKey[speciesKey],
            };
        }
    }
    commitSortedUniqueLayerSpeciesToChunk(
        stateInOut, layerIndex, cellIndex,
        std::span<const SpeciesThicknessContribution>(resolvedSpecies.data(), speciesCount), chunkOut);
}

} // namespace derivean::simulation::crustalSurface
