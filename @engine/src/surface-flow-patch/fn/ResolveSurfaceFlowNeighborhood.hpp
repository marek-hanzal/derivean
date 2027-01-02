#pragma once

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/schema/FixedSurfaceFlowTileKeyBuffer.hpp"
#include "surface-flow-patch/schema/FixedSynchronizedWetDomainGroupList.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <cstddef>
#include <span>
#include <stop_token>
#include <vector>

namespace derivean::engine::planetRun {
struct Snapshot;
} // namespace derivean::engine::planetRun

namespace derivean::engine::surfaceFlowPatch {

struct LocalSurfaceFlowPatch;
struct PersistentSurfaceFlowStore;

struct WetNeighborDomainTarget {
    WorldSurfaceFlowTileKey domainIdentityKey{};
    WorldSurfaceFlowTileKey representativeTileKey{};
};

// Zero-allocation variant returning the sorted Moore 3 x 3 neighborhood tile keys in a fixed stack buffer.
[[nodiscard]] FixedSurfaceFlowTileKeyBuffer collectMooreNeighborhoodTileKeysFixed(
    const WorldSurfaceFlowTileKey& centerKey, double planetRadiusMeters,
    double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters) noexcept;

// Collects the sorted, deduplicated Moore 3 x 3 neighborhood tile keys (center + 4 cardinal + 4 diagonal)
// surrounding centerKey, handling cube-face boundary crossings deterministically.
[[nodiscard]] std::vector<WorldSurfaceFlowTileKey> collectMooreNeighborhoodTileKeys(
    const WorldSurfaceFlowTileKey& centerKey, double planetRadiusMeters,
    double tileStrideMeters = defaultLocalFlowWorldTileStrideMeters);

// Returns true iff activePatch belongs to a localized fluid body (partial-wet tile or domain containing dry rock)
// rather than an unbroken global magma ocean.
[[nodiscard]] bool isLocalizedFluidPatchRegion(const LocalSurfaceFlowPatch& activePatch,
                                               std::span<const WorldSurfaceFlowTileKey> canonicalDomainKeys,
                                               std::size_t activeDomainTileCount) noexcept;

// Scans activePatch's populated 256 m x 256 m neighborhoodBaseOverlay to discover any adjacent canonical
// domains outside excludedDomainIdentityKey containing mobile fluid within the snapshot footprint.
[[nodiscard]] std::vector<WetNeighborDomainTarget> collectWetNeighborDomainKeysFromBaseOverlay(
    const LocalSurfaceFlowPatch& patch, const WorldSurfaceFlowTileKey& excludedDomainIdentityKey);

// Detects all distinct canonical domains owning mobile fluid inside the 3 x 3 Moore neighborhood of dryPatch.
// Fast-paths O(1) on cold solid continents with zero cascade melt and zero liquid Voronoi columns.
[[nodiscard]] std::vector<WetNeighborDomainTarget> detectWetMooreNeighborDomainsForDryPatch(
    const PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& dryPatch, const planetRun::Snapshot& planetSnapshot,
    double planetRadiusMeters, std::stop_token cancellation = {});

// Collects all distinct canonical wet-tile groups in store.tiles overlapping activePatch's 3 x 3 Moore
// neighborhood that share activePatch's canonical substep clock without heap allocations.
[[nodiscard]] FixedSynchronizedWetDomainGroupList collectSynchronizedNeighborhoodWetDomainGroups(
    PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
