#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

inline constexpr std::uint32_t invalidStratigraphyInventorySlot = 0xFFFFFFFFU;

// Compact per-chunk CSR fragment emitted directly by full-planet parallel stratigraphy sweeps,
// avoiding 264-byte per-cell update copies and single-threaded CSR merge passes.
struct StratigraphyChunkInventory {
    std::vector<std::uint32_t> cellIndices;
    std::vector<std::uint32_t> entryCounts;
    std::vector<StratigraphyLayerSpeciesEntry> speciesEntries;
};

// Thread-local per-cell multi-species update emitted during parallel or batched stratigraphy passes.
// entryCount >= 2 inserts/replaces the cell's full species slice; entryCount == 0 removes any prior slice.
struct StratigraphyCellSpeciesUpdate {
    std::uint32_t cellIndex = 0U;
    std::uint8_t entryCount = 0U;
    std::array<StratigraphyLayerSpeciesEntry, maximumIndexedSpeciesKey> entries{};
};

// Builds an O(1) cellIndex -> CSR slot lookup vector when the sparse inventory is non-empty,
// or returns an empty vector when no multi-species cells exist in the layer.
[[nodiscard]] std::vector<std::uint32_t> buildLayerMultiSpeciesSlotLookup(
    const StratigraphyLayerMultiSpeciesInventory& inventory, std::uint32_t cellCount);

// Reuses lookupInOut storage to populate an O(1) cellIndex -> CSR slot lookup table (in parallel when workQueue !=
// nullptr).
void populateLayerMultiSpeciesSlotLookup(const StratigraphyLayerMultiSpeciesInventory& inventory,
                                         std::uint32_t cellCount, std::vector<std::uint32_t>& lookupInOut,
                                         core::WorkQueue* workQueue = nullptr);

// Writes synchronized top-2 summary fields into state and appends any >= 2-species cell directly into a compact
// chunk CSR fragment. Caller guarantees sortedUniqueContributions has strictly ascending unique speciesKey values.
void commitSortedUniqueLayerSpeciesToChunk(CrustalSurfaceState& state, std::uint32_t layerIndex,
                                           std::uint32_t cellIndex,
                                           std::span<const SpeciesThicknessContribution> sortedUniqueContributions,
                                           StratigraphyChunkInventory& chunkOut);

// Copies an unmodified cell's existing sparse CSR species slice directly into a chunk fragment.
void preservePriorInventorySlotToChunk(const StratigraphyLayerMultiSpeciesInventory& inventory, std::uint32_t cellIndex,
                                       std::uint32_t priorSlot, StratigraphyChunkInventory& chunkOut);

// Thread-safe chunk-fragment variant of mixLayerMultiSpeciesComposition: reads the prior species inventory
// (read-only), mixes incomingContributions in double precision, updates the cell's cached scalar/top-2 fields,
// and emits any >= 2-species result directly into chunkOut for lock-free parallel CSR assembly.
void mixLayerMultiSpeciesCompositionIntoChunk(CrustalSurfaceState& state, std::uint32_t layerIndex,
                                              std::uint32_t cellIndex, double existingThicknessMeters,
                                              std::span<const SpeciesThicknessContribution> incomingContributions,
                                              StratigraphyChunkInventory& chunkOut,
                                              std::uint32_t knownInventorySlot = invalidStratigraphyInventorySlot,
                                              bool useKnownSlot = false);

// Concatenates disjoint cell-ordered chunk CSR fragments directly into inventoryInOut in parallel.
void assembleStratigraphyChunkInventories(StratigraphyLayerMultiSpeciesInventory& inventoryInOut,
                                          std::span<const StratigraphyChunkInventory> chunkInventories,
                                          core::WorkQueue* workQueue = nullptr);

// Locates cellIndex inside a canonical sorted sparse inventory via binary search,
// returning invalidStratigraphyInventorySlot if absent.
[[nodiscard]] std::uint32_t findLayerMultiSpeciesSlot(const StratigraphyLayerMultiSpeciesInventory& inventory,
                                                      std::uint32_t cellIndex) noexcept;

// Reads the authoritative complete species thickness inventory [m] for (layerIndex, cellIndex) in ascending
// speciesKey order, falling back cleanly to the cached top-2 summary when no sparse multi-species entry exists.
[[nodiscard]] std::uint32_t readLayerSpeciesThicknesses(
    const CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
    std::span<SpeciesThicknessContribution> entriesOut,
    std::uint32_t knownInventorySlot = invalidStratigraphyInventorySlot, bool useKnownSlot = false) noexcept;

// Writes exact total thickness + synchronized top-2 display summary into state for (layerIndex, cellIndex),
// and appends a sparse multi-species update into updatesOut whenever >= 2 species remain or a prior sparse
// entry must be pruned. Safe for concurrent disjoint cell ranges while layerMultiSpeciesInventories is read-only.
void commitLayerSpeciesComposition(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                                   std::span<const SpeciesThicknessContribution> resolvedContributions,
                                   std::vector<StratigraphyCellSpeciesUpdate>& updatesOut,
                                   bool cellPreviouslyInInventory);

// Rescales pre-read existing species thicknesses if needed to match existingThicknessMeters, merges incoming
// positive contributions in-place into existingInOut, and returns the resulting species entry count.
[[nodiscard]] std::uint32_t mergeExistingAndIncomingSpeciesContributions(
    std::span<SpeciesThicknessContribution> existingInOut, std::uint32_t existingCount, std::uint8_t fallbackPrimaryKey,
    double existingThicknessMeters, std::span<const SpeciesThicknessContribution> incomingContributions) noexcept;

// Thread-safe buffered variant of mixLayerMultiSpeciesComposition: reads the full prior species inventory
// (read-only), mixes incomingContributions in double precision, updates the cell's cached scalar/top-2 fields,
// and emits any sparse inventory update into updatesOut for deterministic post-pass merging.
void mixLayerMultiSpeciesCompositionIntoBuffer(CrustalSurfaceState& state, std::uint32_t layerIndex,
                                               std::uint32_t cellIndex, double existingThicknessMeters,
                                               std::span<const SpeciesThicknessContribution> incomingContributions,
                                               std::vector<StratigraphyCellSpeciesUpdate>& updatesOut,
                                               std::uint32_t knownInventorySlot = invalidStratigraphyInventorySlot,
                                               bool useKnownSlot = false);

// Deterministically merges per-chunk multi-species updates into a layer's canonical sorted CSR inventory.
void applyStratigraphyMultiSpeciesUpdates(StratigraphyLayerMultiSpeciesInventory& inventoryInOut,
                                          std::span<const std::vector<StratigraphyCellSpeciesUpdate>> chunkUpdates);

void applyStratigraphyMultiSpeciesUpdates(StratigraphyLayerMultiSpeciesInventory& inventoryInOut,
                                          std::span<const StratigraphyCellSpeciesUpdate> updates);

// Uniformly scales layer thickness and any sparse multi-species entries for a set of cells (e.g. basal return).
void scaleLayerMultiSpeciesCells(CrustalSurfaceState& state, std::uint32_t layerIndex,
                                 std::span<const std::uint32_t> cellIndices,
                                 std::span<const double> retentionFactorsByCell);

// Read-only prior-step snapshot of a single stratigraphic layer for lock-free conservative parallel gather passes.
struct StratigraphyLayerSnapshot {
    std::vector<float> priorThicknessMeters;
    std::vector<std::uint8_t> priorPrimarySpeciesKeys;
    std::vector<std::uint8_t> priorSecondarySpeciesKeys;
    std::vector<std::uint8_t> priorSecondaryFractionBytes;
    StratigraphyLayerMultiSpeciesInventory priorInventory;
    std::vector<std::uint32_t> priorInventorySlots;
};

// Captures a single layer's state into snapshotOut (swapping out its sparse CSR inventory) for parallel gather updates.
void captureStratigraphyLayerSnapshot(CrustalSurfaceState& stateInOut, std::uint32_t layerIndex,
                                      StratigraphyLayerSnapshot& snapshotOut, core::WorkQueue* workQueue = nullptr);

// Accumulates transferredThickness [m] from sourceCellIndex's snapshot species inventory proportionally into
// speciesThicknessByKey / activeSpeciesMaskInOut, preserving every active species with zero truncation.
void accumulateSnapshotLayerSpecies(const StratigraphyLayerSnapshot& snapshot, std::uint32_t sourceCellIndex,
                                    double totalSourceThicknessMeters, double transferredThicknessMeters,
                                    std::array<double, maximumIndexedSpeciesKey>& speciesThicknessByKey,
                                    std::uint32_t& activeSpeciesMaskInOut) noexcept;

// Packs active species bits from speciesThicknessByKey in ascending key order and commits directly to localChunk.
void commitActiveSpeciesMaskToChunk(CrustalSurfaceState& stateInOut, std::uint32_t layerIndex, std::uint32_t cellIndex,
                                    const std::array<double, maximumIndexedSpeciesKey>& speciesThicknessByKey,
                                    std::uint32_t activeSpeciesMask, StratigraphyChunkInventory& chunkOut);

// Finds the initial sorted CSR cursor for a monotone cell sweep starting at beginCell.
[[nodiscard]] inline std::size_t findStratigraphyInventoryCursorStart(
    const std::vector<std::uint32_t>& sortedCellIndices, std::uint32_t beginCell) noexcept {
    if (sortedCellIndices.empty()) {
        return 0U;
    }
    return static_cast<std::size_t>(std::ranges::lower_bound(sortedCellIndices, beginCell) - sortedCellIndices.begin());
}

// Advances a monotone CSR cursor to targetCell in amortized O(1) time without dense slot lookup tables.
[[nodiscard]] inline std::uint32_t advanceStratigraphyInventoryCursor(
    const std::vector<std::uint32_t>& sortedCellIndices, std::size_t& cursorInOut, std::uint32_t targetCell) noexcept {
    while (cursorInOut < sortedCellIndices.size() && sortedCellIndices[cursorInOut] < targetCell) {
        ++cursorInOut;
    }
    return (cursorInOut < sortedCellIndices.size() && sortedCellIndices[cursorInOut] == targetCell)
               ? static_cast<std::uint32_t>(cursorInOut)
               : invalidStratigraphyInventorySlot;
}

} // namespace derivean::simulation::crustalSurface
