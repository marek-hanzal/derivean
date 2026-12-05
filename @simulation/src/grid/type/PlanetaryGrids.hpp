#pragma once

#include "grid/type/DetailGrid.hpp"
#include "grid/type/GridTags.hpp"
#include "grid/type/IcoGrid.hpp"

#include <cstdint>
#include <memory>

namespace derivean::grid {

template <SpatialGridTag SrcTag, SpatialGridTag DstTag>
struct TypedRemapPlan;

// Single internal specification mapping semantic planetary layers to icosahedral subdivision levels.
// Domain physics never inspects subdivision levels directly; only grid construction and checkpoints do.
//
// Desktop Performance & Memory SLO Gate (#65 / MR-6, 4+ worker threads):
//   - Standard `{5, 5, 7}` (~223 / ~223 / ~55.8 km): measured 281.0 ms/Myr (4.0 Ga in 1,124 s),
//     799.6 MB peak evolution RSS, 0 halts across 4,619 steps, conservation < 3.5e-14.
//   - Fine-tectonic `{5, 6, 7}` (~223 / ~111 / ~55.8 km): measured 4,404 ms/Myr (15.7x slower,
//     81.9% in 40,962-cell viscoplastic Picard+CG), 1,366 MB RSS, Hadean halt at 62.26 Myr.
//   - Promotion criteria for `fineTectonic()` -> `standard()`: <= 600 ms/Myr on 4 desktop threads,
//     <= 1.0 GB peak evolution RSS, and 0 transactional halts across multi-seed 4.0 Ga runs.
struct PlanetaryGridSpec {
    int32_t synopticLevel{5};  // ~223 km atmosphere/climate spacing
    int32_t tectonicLevel{5};  // ~223 km Standard (L6 ~112 km via fineTectonic() once SLO met)
    int32_t catchmentLevel{7}; // ~55.8 km decoupled catchment/drainage spacing

    constexpr bool operator==(const PlanetaryGridSpec&) const noexcept = default;

    static constexpr PlanetaryGridSpec legacyMatched() noexcept { return {5, 5, 7}; }
    static constexpr PlanetaryGridSpec standard() noexcept { return {5, 5, 7}; }
    static constexpr PlanetaryGridSpec fineTectonic() noexcept { return {5, 6, 7}; }
    static constexpr PlanetaryGridSpec fromLevels(int32_t synoptic, int32_t tectonic, int32_t catchment) noexcept {
        return {synoptic, tectonic, catchment};
    }
    static constexpr PlanetaryGridSpec fromLegacyLevel(int32_t level) noexcept {
        const int32_t catchLvl = level <= 5 ? level + 2 : (level == 6 ? 7 : level);
        return {level, level, catchLvl};
    }
};

// Immutable multi-resolution spherical Voronoi hierarchy.
struct PlanetaryGrids {
    PlanetaryGridSpec spec{};
    std::shared_ptr<const IcoGrid> synoptic;
    std::shared_ptr<const IcoGrid> tectonic;
    std::shared_ptr<const IcoGrid> catchment;
    std::shared_ptr<const DetailGrid> catchmentDetail;
    std::shared_ptr<const TypedRemapPlan<TectonicTag, SynopticTag>> tectonicToSynoptic;
    bool operator==(const PlanetaryGrids&) const = default;
};

// Returns a cached immutable IcoGrid for the given subdivision level (thread-safe).
std::shared_ptr<const IcoGrid> cachedIcoGrid(int level);

// Builds or retrieves cached grids for all three semantic layers with unified Voronoi geometry.
PlanetaryGrids makePlanetaryGrids(PlanetaryGridSpec spec);

} // namespace derivean::grid
