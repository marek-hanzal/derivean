#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {

inline constexpr std::uint32_t crustalStratigraphyLayerCount = 4U;
inline constexpr std::uint32_t basementLayerIndex = 0U;
inline constexpr std::uint32_t lowerCrustLayerIndex = 1U;
inline constexpr std::uint32_t upperCrustLayerIndex = 2U;
inline constexpr std::uint32_t surfaceCapLayerIndex = 3U;

// Exact per-species thickness entry inside a multi-species stratigraphic layer cell.
struct StratigraphyLayerSpeciesEntry {
    std::uint8_t speciesKey = 0U;
    float thicknessMeters = 0.0F;

    bool operator==(const StratigraphyLayerSpeciesEntry&) const = default;
};

// Compact canonical sparse inventory for one stratigraphic layer storing all active species for cells
// carrying >= 2 species. Empty and single-species cells store zero entries here and are represented
// exactly by layerThicknessMeters + layerPrimarySpeciesKeys; layerPrimary/Secondary* are maintained
// as a synchronized cached top-2 summary for display consumers.
struct StratigraphyLayerMultiSpeciesInventory {
    // Strictly ascending unique cell indices carrying >= 2 active species.
    std::vector<std::uint32_t> cellIndices;
    // CSR offsets into speciesEntries (empty when cellIndices is empty, else cellIndices.size() + 1).
    std::vector<std::uint32_t> entryOffsets;
    // Per-cell species entries sorted strictly ascending by speciesKey within each cell slice.
    std::vector<StratigraphyLayerSpeciesEntry> speciesEntries;

    bool operator==(const StratigraphyLayerMultiSpeciesInventory&) const = default;
};

// Authoritative 2D high-resolution crustal shell state on Voronoi level
// L_surface = min(mantleSubdivisionLevel + 2, maximumPlanetarySubdivisionLevel).
// At production L=5 3D mantle, L_surface = 7 (163,842 Voronoi cells, ~56 km spacing, ~60 bytes/cell = ~9.8 MiB).
struct CrustalSurfaceState {
    std::uint32_t subdivisionLevel = 0U;
    std::uint32_t mantleSubdivisionLevel = 0U;
    std::uint32_t cellCount = 0U;
    std::uint64_t revision = 0U;
    double planetRadiusMeters = 0.0;

    // Quantitative strain-localization metrics (Tackley 2000; Bercovici & Ricard 2014).
    // platenessMetric = 1 - f80, where f80 is the smallest area fraction carrying 80% of integrated strain rate.
    double platenessMetric = 0.0;
    // Fraction of surface area whose local strain rate is below half the area-weighted planetary mean.
    double rigidInteriorAreaFraction = 0.0;

    // Compact 4-layer stratigraphy: [0] Basement, [1] Lower Crust, [2] Upper Crust, [3] Surface Cap.
    // layerPrimary/Secondary* act as a synchronized top-2 display summary; layerMultiSpeciesInventories
    // holds the authoritative complete species thicknesses for all cells carrying >= 2 active species.
    std::array<std::vector<float>, crustalStratigraphyLayerCount> layerThicknessMeters{};
    std::array<std::vector<std::uint8_t>, crustalStratigraphyLayerCount> layerPrimarySpeciesKeys{};
    std::array<std::vector<std::uint8_t>, crustalStratigraphyLayerCount> layerSecondarySpeciesKeys{};
    std::array<std::vector<std::uint8_t>, crustalStratigraphyLayerCount> layerSecondaryFractionBytes{};
    std::array<StratigraphyLayerMultiSpeciesInventory, crustalStratigraphyLayerCount> layerMultiSpeciesInventories{};

    // Authoritative surface elevation relative to planetary mean radius (Airy isostasy + dynamic topography).
    std::vector<float> surfaceElevationMeters;
    // Solved 2D thin-shell visco-plastic plate velocity in local (east, north) tangent coordinates.
    std::vector<float> plateVelocityEastMetersPerSecond;
    std::vector<float> plateVelocityNorthMetersPerSecond;
    // Persistent continuous strain-weakening damage D in [0, 1] (Bercovici & Ricard 2014).
    std::vector<float> plasticDamage;
    // Local second invariant of the 2D horizontal plate strain-rate tensor [1/s].
    std::vector<float> strainRateInvariantPerSecond;
    // Authoritative outer radiating surface skin temperature [K] (Stefan conductive lid + surface fluid flux).
    std::vector<float> surfaceSkinTemperatureKelvin;
    // Cumulative physically emplaced surface fluid thickness [m] on each L_surface cell.
    std::vector<float> emplacedSurfaceFluidThicknessMeters;
    // Area-averaged radiative surface heat flux [W/m^2] from emplaced/cooling surface fluid (0 when equilibrated).
    std::vector<float> surfaceFluidHeatFluxWattsPerSquareMeter;
    // Authoritative physical impact crater catalog (macro basins 4-300 km + per-cell mesoscale bombardment state).
    crustalImpacts::ImpactCraterCatalog impactCatalog{};

    bool operator==(const CrustalSurfaceState&) const = default;
};

} // namespace derivean::simulation::crustalSurface
