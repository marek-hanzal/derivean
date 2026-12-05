#pragma once

#include "astronomy/fn/Tide.hpp"
#include "geometry/type/Vec3.hpp"
#include "grid/type/GridTags.hpp"

#include <cstdint>
#include <vector>

namespace derivean::ocean {

// Marine basin water inventory, bathymetry wet mask, sea level, and tidal moments (TectonicTag owner).
struct MarineBasinState {
    double seaLevel{};                     // m above PlanetRadius
    int32_t marineSourceCell{-1};          // representative cell of the published reference ocean
    double surfaceWater{};                 // m³ condensed liquid geometry inventory (marine and fresh)
    double salinity{};                     // kg/m³ ocean salinity
    std::vector<double> marineCellM3;      // m³ of primary and detached marine liquid per TectonicGrid cell
    std::vector<uint8_t> oceanWet;         // 1 = strictly flooded connected ocean cell (no shoreline dilation; DREV-015/041)
    std::vector<float> oceanMask;          // 1.0 = hydrologically ocean-connected (or 1-ring shoreline), 0.0 = landlocked interior
    std::vector<double> marinePoolLevel;   // retained overflow below its sill, excluded from oceanWet
    astronomy::WetTideMoments tideMoments; // exact degree-1/2/3 moments of `oceanWet` for O(1) volume-conserving tide mean

    [[nodiscard]] grid::CellId<grid::TectonicTag> marineSourceId() const noexcept {
        return grid::CellId<grid::TectonicTag>{marineSourceCell};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, double> marineCellSpan() noexcept {
        return grid::GridSpan<grid::TectonicTag, double>{marineCellM3};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const double> marineCellSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const double>{marineCellM3};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, uint8_t> oceanWetSpan() noexcept {
        return grid::GridSpan<grid::TectonicTag, uint8_t>{oceanWet};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const uint8_t> oceanWetSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const uint8_t>{oceanWet};
    }
    bool operator==(const MarineBasinState&) const = default;
};

// Diagnostics from the last barotropic gyre & island-rule solve.
struct OceanSolveDiagnostics {
    bool gyreConverged{true};
    int gyreIterations{};
    double gyreRelativeResidual{};
    int32_t basinCount{};
    int32_t islandCount{};
    double maxPeclet{};
    bool operator==(const OceanSolveDiagnostics&) const = default;
};

// Coupled ocean circulation fields (Stommel gyres with Godfrey island rule, Ekman upwelling,
// directional 2-layer thermohaline overturning, sea-ice brine rejection, convergence fog, and deep redox).
struct OceanCirculationState {
    std::vector<geometry::Vec3> oceanCurrent;  // m/s surface ocean velocity in ECEF ℝ³ (zero on dry land)
    std::vector<float> seaSurfaceTemp;         // K coupled sea surface temperature
    std::vector<float> oceanSalinity;          // kg/m³ surface salinity
    std::vector<float> oceanUpwelling;         // m/s Ekman vertical upwelling (>0 cold deep water rising)
    std::vector<float> seaIce;                 // 0..1 polar sea-ice concentration on wet ocean cells (Millero 1978)
    std::vector<double> barotropicEdgeFluxM3S; // m³/s exact streamfunction volume flux across IcoGrid::edges (left -> right)
    std::vector<double> saltMassKg;            // kg authoritative per-cell dissolved salt mass conserved across depth changes
    std::vector<double> prevMarineDepthM;      // m marine water column depth from the prior ocean solve (0 on dry cells)
    float overturningStrength{};               // normalized global thermohaline overturning intensity (~1.0 modern AMOC)
    std::vector<float> convergenceFog;         // 0..1 warm/cold surface current convergence fog flag (Phase 4 coastal fog)
    std::vector<float> deepVentilation;        // 0..1 deep-ocean oxygen ventilation index (Demaison & Moore 1980)
    std::vector<float> anoxiaIndex;            // 0..1 deep seafloor anoxia index (Jenkyns 2010)
    std::vector<float> blackShaleDepositedM;   // m accumulated organic-rich seafloor black shale precursor
    OceanSolveDiagnostics diagnostics{};

    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const float> sstSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const float>{seaSurfaceTemp};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const float> salinitySpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const float>{oceanSalinity};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const float> seaIceSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const float>{seaIce};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const float> convergenceFogSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const float>{convergenceFog};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const float> deepVentilationSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const float>{deepVentilation};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const float> anoxiaIndexSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const float>{anoxiaIndex};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const float> blackShaleSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const float>{blackShaleDepositedM};
    }
    bool operator==(const OceanCirculationState&) const = default;
};

// Combined marine state exposing distinct MarineBasinState and OceanCirculationState sub-objects.
struct OceanState : MarineBasinState, OceanCirculationState {
    bool operator==(const OceanState&) const = default;
};

} // namespace derivean::ocean
