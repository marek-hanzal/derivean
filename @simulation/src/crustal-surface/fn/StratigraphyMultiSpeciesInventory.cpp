// Cohesive sparse CSR multi-species stratigraphy inventory owner (~360 lines): O(1) slot lookup construction,
// exact multi-species readback, synchronized top-2 display summary updates, canonical sorted CSR merging, and scaling.
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustalSurface {
namespace {

void mergeSortedUpdatesIntoInventory(StratigraphyLayerMultiSpeciesInventory& inventoryInOut,
                                     std::span<const StratigraphyCellSpeciesUpdate> sortedUpdates) {
    if (sortedUpdates.empty()) {
        return;
    }

    StratigraphyLayerMultiSpeciesInventory merged{};
    const std::size_t existingCount = inventoryInOut.cellIndices.size();
    merged.cellIndices.reserve(existingCount + sortedUpdates.size());
    merged.entryOffsets.reserve(existingCount + sortedUpdates.size() + 1U);
    merged.speciesEntries.reserve(inventoryInOut.speciesEntries.size() + sortedUpdates.size() * 3U);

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
    std::size_t updateCursor = 0U;
    while (existingCursor < existingCount || updateCursor < sortedUpdates.size()) {
        if (updateCursor < sortedUpdates.size()) {
            while (updateCursor + 1U < sortedUpdates.size() &&
                   sortedUpdates[updateCursor + 1U].cellIndex == sortedUpdates[updateCursor].cellIndex) {
                ++updateCursor;
            }
        }
        if (existingCursor < existingCount &&
            (updateCursor >= sortedUpdates.size() ||
             inventoryInOut.cellIndices[existingCursor] < sortedUpdates[updateCursor].cellIndex)) {
            appendExistingSlot(existingCursor++);
        } else if (updateCursor < sortedUpdates.size() &&
                   (existingCursor >= existingCount ||
                    sortedUpdates[updateCursor].cellIndex < inventoryInOut.cellIndices[existingCursor])) {
            appendUpdate(sortedUpdates[updateCursor++]);
        } else {
            appendUpdate(sortedUpdates[updateCursor++]);
            ++existingCursor;
        }
    }

    if (!merged.cellIndices.empty()) {
        merged.entryOffsets.push_back(static_cast<std::uint32_t>(merged.speciesEntries.size()));
    }
    inventoryInOut = std::move(merged);
}

} // namespace

std::vector<std::uint32_t> buildLayerMultiSpeciesSlotLookup(const StratigraphyLayerMultiSpeciesInventory& inventory,
                                                            std::uint32_t cellCount) {
    if (inventory.cellIndices.empty()) {
        return {};
    }
    std::vector<std::uint32_t> lookup(cellCount, invalidStratigraphyInventorySlot);
    const std::size_t populatedCount = inventory.cellIndices.size();
    for (std::size_t slot = 0U; slot < populatedCount; ++slot) {
        const std::uint32_t cellIndex = inventory.cellIndices[slot];
        if (cellIndex < cellCount) {
            lookup[cellIndex] = static_cast<std::uint32_t>(slot);
        }
    }
    return lookup;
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

    // Filter out any float-underflow entries and sort strictly ascending by speciesKey for canonical storage.
    std::uint32_t positiveCount = 0U;
    double totalThickness = 0.0;
    for (std::uint32_t index = 0U; index < entryCount; ++index) {
        const float storedThickness = static_cast<float>(merged[index].thicknessMeters);
        if (storedThickness > 0.0F && std::isfinite(storedThickness)) {
            merged[positiveCount++] = merged[index];
            totalThickness += merged[index].thicknessMeters;
        }
    }
    entryCount = positiveCount;
    if (entryCount == 0U || !(totalThickness > 0.0)) {
        state.layerThicknessMeters[layerIndex][cellIndex] = 0.0F;
        state.layerSecondarySpeciesKeys[layerIndex][cellIndex] = 0U;
        state.layerSecondaryFractionBytes[layerIndex][cellIndex] = 0U;
        if (cellPreviouslyInInventory) {
            updatesOut.push_back(StratigraphyCellSpeciesUpdate{.cellIndex = cellIndex, .entryCount = 0U});
        }
        return;
    }

    std::sort(merged.begin(), merged.begin() + entryCount,
              [](const SpeciesThicknessContribution& left, const SpeciesThicknessContribution& right) noexcept {
                  return left.speciesKey < right.speciesKey;
              });

    std::uint32_t bestPrimary = 0U;
    std::uint32_t bestSecondary = entryCount;
    for (std::uint32_t index = 1U; index < entryCount; ++index) {
        if (merged[index].thicknessMeters > merged[bestPrimary].thicknessMeters ||
            (merged[index].thicknessMeters == merged[bestPrimary].thicknessMeters &&
             merged[index].speciesKey < merged[bestPrimary].speciesKey)) {
            bestPrimary = index;
        }
    }
    for (std::uint32_t index = 0U; index < entryCount; ++index) {
        if (index == bestPrimary) {
            continue;
        }
        if (bestSecondary == entryCount || merged[index].thicknessMeters > merged[bestSecondary].thicknessMeters ||
            (merged[index].thicknessMeters == merged[bestSecondary].thicknessMeters &&
             merged[index].speciesKey < merged[bestSecondary].speciesKey)) {
            bestSecondary = index;
        }
    }

    state.layerThicknessMeters[layerIndex][cellIndex] = static_cast<float>(totalThickness);
    state.layerPrimarySpeciesKeys[layerIndex][cellIndex] = merged[bestPrimary].speciesKey;
    if (bestSecondary < entryCount && merged[bestSecondary].thicknessMeters > 0.0) {
        const double combinedTopTwo = merged[bestPrimary].thicknessMeters + merged[bestSecondary].thicknessMeters;
        const double secondaryFraction =
            combinedTopTwo > 0.0 ? std::clamp(merged[bestSecondary].thicknessMeters / combinedTopTwo, 0.0, 0.5) : 0.0;
        const std::uint8_t quantized =
            static_cast<std::uint8_t>(std::clamp<long>(std::lround(secondaryFraction * 255.0), 0L, 127L));
        state.layerSecondarySpeciesKeys[layerIndex][cellIndex] = quantized > 0U ? merged[bestSecondary].speciesKey : 0U;
        state.layerSecondaryFractionBytes[layerIndex][cellIndex] = quantized;
    } else {
        state.layerSecondarySpeciesKeys[layerIndex][cellIndex] = 0U;
        state.layerSecondaryFractionBytes[layerIndex][cellIndex] = 0U;
    }

    if (entryCount >= 2U) {
        StratigraphyCellSpeciesUpdate update{
            .cellIndex = cellIndex,
            .entryCount = static_cast<std::uint8_t>(entryCount),
        };
        for (std::uint32_t index = 0U; index < entryCount; ++index) {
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
    for (const auto& chunk : chunkUpdates) {
        totalUpdateCount += chunk.size();
    }
    if (totalUpdateCount == 0U) {
        return;
    }

    std::vector<StratigraphyCellSpeciesUpdate> flatUpdates;
    flatUpdates.reserve(totalUpdateCount);
    bool isAlreadySorted = true;
    std::uint32_t previousCell = 0U;
    bool hasPrevious = false;
    for (const auto& chunk : chunkUpdates) {
        for (const auto& update : chunk) {
            if (hasPrevious && update.cellIndex < previousCell) {
                isAlreadySorted = false;
            }
            previousCell = update.cellIndex;
            hasPrevious = true;
            flatUpdates.push_back(update);
        }
    }
    if (!isAlreadySorted) {
        std::ranges::stable_sort(flatUpdates, [](const StratigraphyCellSpeciesUpdate& left,
                                                 const StratigraphyCellSpeciesUpdate& right) noexcept {
            return left.cellIndex < right.cellIndex;
        });
    }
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
    std::vector<StratigraphyCellSpeciesUpdate> sorted(updates.begin(), updates.end());
    std::ranges::stable_sort(
        sorted, [](const StratigraphyCellSpeciesUpdate& left, const StratigraphyCellSpeciesUpdate& right) noexcept {
            return left.cellIndex < right.cellIndex;
        });
    mergeSortedUpdatesIntoInventory(inventoryInOut, sorted);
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
