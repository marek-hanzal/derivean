#pragma once

#include "grid/type/DetailGrid.hpp"
#include "grid/type/IcoGrid.hpp"

#include <cstdint>
#include <memory>

namespace derivean::grid {

// Single internal specification mapping semantic planetary layers to icosahedral subdivision levels.
// Domain physics never inspects subdivision levels directly; only grid construction and checkpoints do.
struct PlanetaryGridSpec {
    int32_t synopticLevel{5};  // ~223 km default atmosphere/climate spacing
    int32_t tectonicLevel{5};  // ~223 km matched transitional; ~112 km (level 6) target Standard
    int32_t catchmentLevel{7}; // ~55.8 km decoupled catchment/drainage spacing

    constexpr bool operator==(const PlanetaryGridSpec&) const noexcept = default;

    static constexpr PlanetaryGridSpec legacyMatched() noexcept { return {5, 5, 7}; }
    static constexpr PlanetaryGridSpec standard() noexcept { return {5, 6, 7}; }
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
    bool operator==(const PlanetaryGrids&) const = default;
};

// Returns a cached immutable IcoGrid for the given subdivision level (thread-safe).
std::shared_ptr<const IcoGrid> cachedIcoGrid(int level);

// Builds or retrieves cached grids for all three semantic layers with unified Voronoi geometry.
PlanetaryGrids makePlanetaryGrids(PlanetaryGridSpec spec);

} // namespace derivean::grid
