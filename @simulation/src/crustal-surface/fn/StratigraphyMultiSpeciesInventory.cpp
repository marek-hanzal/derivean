// Cohesive sparse CSR multi-species stratigraphy inventory owner (~570 lines): O(1) slot lookup construction,
// exact multi-species readback, synchronized top-2 display summary updates, canonical sorted CSR merging, and scaling.
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <numeric>

namespace derivean::simulation::crustalSurface {
namespace {

template <typename PeekNextUpdate, typename AdvanceUpdate>
void mergeOrderedUpdateStream(StratigraphyLayerMultiSpeciesInventory& inventoryInOut, std::size_t expectedUpdateCount,
                              PeekNextUpdate&& peekNextUpdate, AdvanceUpdate&& advanceUpdate) {
    if (expectedUpdateCount == 0U) {
        return;
    }

    StratigraphyLayerMultiSpeciesInventory merged{};
    const std::size_t existingCount = inventoryInOut.cellIndices.size();
    merged.cellIndices.reserve(existingCount + expectedUpdateCount);
    merged.entryOffsets.reserve(existingCount + expectedUpdateCount + 1U);
    merged.speciesEntries.reserve(inventoryInOut.speciesEntries.size() + expectedUpdateCount * 3U);

    const auto appendExistingSlot = [&](std::size_t slot) {
        const std::uint32_t beginOffset = inventoryInOut.entryOffsets[slot];
        const std::uint32_t endOffset = inventoryInOut.entryOffsets[slot + 1U];
        if (endOffset <= beginOffset) {
            return;
        }
        merged.cellIndices.push_back(inventoryInOut.cellIndices[slot]);
        merged.entryOffsets.push_back(static_cast<std::uint32_t>(merged.speciesEntries.size()));
        merged.speciesEntries.insert(merged.speciesEntries.end(), inventoryInOut.speciesEntries.begin() + beginOffset,
                                     inventoryInOut.speciesEntries.begin() + endOffset);
    };

    const auto appendUpdate = [&](const StratigraphyCellSpeciesUpdate& update) {
        if (update.entryCount < 2U) {
            return;
        }
        merged.cellIndices.push_back(update.cellIndex);
        merged.entryOffsets.push_back(static_cast<std::uint32_t>(merged.speciesEntries.size()));
        for (std::uint8_t index = 0U; index < update.entryCount; ++index) {
            merged.speciesEntries.push_back(update.entries[index]);
        }
    };

    std::size_t existingCursor = 0U;
    for (;;) {
        const StratigraphyCellSpeciesUpdate* currentUpdate = peekNextUpdate();
        if (existingCursor >= existingCount && currentUpdate == nullptr) {
            break;
        }
        if (existingCursor < existingCount &&
            (currentUpdate == nullptr || inventoryInOut.cellIndices[existingCursor] < currentUpdate->cellIndex)) {
            appendExistingSlot(existingCursor++);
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
    mergeOrderedUpdateStream(inventoryInOut, updateCount, peekNext, advance);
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

void mixLayerMultiSpeciesCompositionIntoBuffer(CrustalSurfaceState& state, std::uint32_t layerIndex,
                                               std::uint32_t cellIndex, double existingThicknessMeters,
                                               std::span<const SpeciesThicknessContribution> incomingContributions,
                                               std::vector<StratigraphyCellSpeciesUpdate>& updatesOut,
                                               std::uint32_t knownInventorySlot, bool useKnownSlot) {
    const std::uint32_t slot =
        useKnownSlot ? knownInventorySlot
                     : findLayerMultiSpeciesSlot(state.layerMultiSpeciesInventories[layerIndex], cellIndex);
    const bool cellPreviouslyInInventory = (slot != invalidStratigraphyInventorySlot);

    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> combined{};
    std::uint32_t combinedCount = 0U;
    const double safeExisting = std::max(existingThicknessMeters, 0.0);
    if (safeExisting > 0.0) {
        combinedCount = readLayerSpeciesThicknesses(state, layerIndex, cellIndex, combined, slot, true);
        double readSum = 0.0;
        for (std::uint32_t index = 0U; index < combinedCount; ++index) {
            readSum += combined[index].thicknessMeters;
        }
        if (readSum > 0.0) {
            if (std::abs(readSum - safeExisting) > 1.0e-5 * std::max(safeExisting, 1.0e-12)) {
                const double scaleFactor = safeExisting / readSum;
                for (std::uint32_t index = 0U; index < combinedCount; ++index) {
                    combined[index].thicknessMeters *= scaleFactor;
                }
            }
        } else {
            const std::uint8_t primaryKey = state.layerPrimarySpeciesKeys[layerIndex][cellIndex];
            if (primaryKey != 0U) {
                combined[0] = SpeciesThicknessContribution{.speciesKey = primaryKey, .thicknessMeters = safeExisting};
                combinedCount = 1U;
            }
        }
    }

    for (const auto& entry : incomingContributions) {
        if (entry.speciesKey == 0U || !(entry.thicknessMeters > 0.0) || !std::isfinite(entry.thicknessMeters)) {
            continue;
        }
        bool merged = false;
        for (std::uint32_t index = 0U; index < combinedCount; ++index) {
            if (combined[index].speciesKey == entry.speciesKey) {
                combined[index].thicknessMeters += entry.thicknessMeters;
                merged = true;
                break;
            }
        }
        if (!merged && combinedCount < maximumIndexedSpeciesKey) {
            combined[combinedCount++] = entry;
        }
    }

    commitLayerSpeciesComposition(state, layerIndex, cellIndex,
                                  std::span<const SpeciesThicknessContribution>(combined.data(), combinedCount),
                                  updatesOut, cellPreviouslyInInventory);
}

void applyStratigraphyMultiSpeciesUpdates(StratigraphyLayerMultiSpeciesInventory& inventoryInOut,
                                          std::span<const std::vector<StratigraphyCellSpeciesUpdate>> chunkUpdates) {
    std::size_t totalUpdateCount = 0U;
    bool isAlreadySorted = true;
    std::uint32_t previousCell = 0U;
    bool hasPrevious = false;
    for (const auto& chunk : chunkUpdates) {
        totalUpdateCount += chunk.size();
        for (const auto& update : chunk) {
            if (hasPrevious && update.cellIndex < previousCell) {
                isAlreadySorted = false;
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
        const auto peekNext = [&]() noexcept -> const StratigraphyCellSpeciesUpdate* {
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
        const auto advance = [&]() noexcept {
            ++itemCursor;
            advanceToNextChunkUpdate();
        };
        mergeOrderedUpdateStream(inventoryInOut, totalUpdateCount, peekNext, advance);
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

} // namespace derivean::simulation::crustalSurface
