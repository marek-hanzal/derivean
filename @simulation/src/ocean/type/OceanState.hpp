#pragma once

#include "astronomy/fn/Tide.hpp"
#include "geometry/type/Vec3.hpp"

#include <cstdint>
#include <vector>

namespace derivean::ocean {

// Marine water inventory, sea-level mask, tidal moments, and coupled ocean circulation per Voronoi cell.
struct OceanState {
    double seaLevel{};                     // m above PlanetRadius
    int32_t marineSourceCell{-1};          // representative cell of the published reference ocean
    double surfaceWater{};                 // m³ condensed liquid geometry inventory (marine and fresh)
    double salinity{};                     // kg/m³ ocean salinity
    std::vector<double> marineCellM3;      // m³ of primary and detached marine liquid per Voronoi cell
    std::vector<uint8_t> oceanWet;         // 1 = strictly flooded connected ocean cell (no shoreline dilation; DREV-015/041)
    std::vector<float> oceanMask;          // 1.0 = hydrologically ocean-connected (or 1-ring shoreline), 0.0 = landlocked interior
    std::vector<double> marinePoolLevel;   // retained overflow below its sill, excluded from oceanWet
    astronomy::WetTideMoments tideMoments; // exact degree-1/2/3 moments of `oceanWet` for O(1) volume-conserving tide mean
    // Coupled ocean circulation fields (Stommel gyres, Ekman upwelling, thermohaline SST/salinity).
    std::vector<geometry::Vec3> oceanCurrent; // m/s surface ocean velocity in ECEF ℝ³ (zero on dry land)
    std::vector<float> seaSurfaceTemp;        // K coupled sea surface temperature
    std::vector<float> oceanSalinity;         // kg/m³ surface salinity
    std::vector<float> oceanUpwelling;        // m/s Ekman vertical upwelling (>0 cold deep water rising)
    std::vector<float> seaIce;                // 0..1 polar sea-ice concentration on wet ocean cells (Millero 1978)
};

} // namespace derivean::ocean
