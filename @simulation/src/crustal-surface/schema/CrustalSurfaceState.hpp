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
    std::array<std::vector<float>, crustalStratigraphyLayerCount> layerThicknessMeters{};
    std::array<std::vector<std::uint8_t>, crustalStratigraphyLayerCount> layerPrimarySpeciesKeys{};
    std::array<std::vector<std::uint8_t>, crustalStratigraphyLayerCount> layerSecondarySpeciesKeys{};
    std::array<std::vector<std::uint8_t>, crustalStratigraphyLayerCount> layerSecondaryFractionBytes{};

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
