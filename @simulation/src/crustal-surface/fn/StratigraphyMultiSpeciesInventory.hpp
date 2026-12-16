#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {

inline constexpr std::uint32_t invalidStratigraphyInventorySlot = 0xFFFFFFFFU;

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

} // namespace derivean::simulation::crustalSurface
