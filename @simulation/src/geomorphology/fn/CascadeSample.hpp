#pragma once

#include "geometry/type/Vec3.hpp"
#include "geomorphology/type/CascadeTile.hpp"

namespace derivean::geomorphology {

// Lightweight read-only query interface implemented by runtime cascade caches (e.g. `CascadeCacheService`)
// so `terrain::sampleTerrain`, voxel streaming, and distant horizon LOD meshes read active cubed-sphere
// `Site -> Local -> Region` tiles without coupling `@simulation` to `@engine` or cache storage.
struct CascadeSampleProvider {
    virtual ~CascadeSampleProvider() = default;

    // Samples the finest ready cascade tile covering `unitDir` (`valid == false` when none is ready).
    [[nodiscard]] virtual CascadeSurfaceSample sampleCascade(
        geometry::Vec3 unitDir, double filterMeters = 0.0) const noexcept = 0;

    // Monotonic revision bumped whenever ready cascade tiles change or focus reprioritizes.
    [[nodiscard]] virtual uint64_t cascadeRevision() const noexcept { return 0u; }
};

// Continuous 3D ECEF query into a compiled cubed-sphere `CascadeTile` (interior + apron).
// Projects `unitDir` onto `tile.key.face` so apron queries across cube-face edges and corners
// stay continuous without sibling tile lookups.
CascadeSurfaceSample sampleCascadeTile(const CascadeTile& tile, geometry::Vec3 unitDir) noexcept;

// Measures exact area-weighted integrals over the interior nodes of `tile`.
CascadeConservationBudget measureCascadeBudget(const CascadeTile& tile) noexcept;

// Computes the maximum relative conservation error across elevation, bedrock, sediment, water,
// ice, river discharge, and all 4 lithology channels against `tile.parentBudget`.
double cascadeConservationError(const CascadeTile& tile) noexcept;

} // namespace derivean::geomorphology
