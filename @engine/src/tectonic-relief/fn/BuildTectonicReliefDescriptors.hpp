#pragma once

#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "tectonic-relief/constant/TectonicReliefConstants.hpp"
#include "tectonic-relief/schema/PlanetaryTectonicRelief.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <memory>
#include <span>

namespace derivean::engine::tectonicRelief {

// Builds deterministic per-Voronoi-column multi-scale tectonic, volcanic, and solidified basaltic dune descriptors
// directly from the committed planetary Voronoi state and optional Phase 4A crustal-tectonics diagnostics.
[[nodiscard]] std::shared_ptr<const PlanetaryTectonicRelief> buildPlanetaryTectonicRelief(
    const world::voronoiSphere::VoronoiSphereGrid& grid, double referenceRadiusMeters,
    std::span<const double> columnElevationsMeters, std::span<const double> columnTemperaturesKelvin,
    std::span<const double> columnIronFractions, std::span<const double> columnLiquidFractions,
    const simulation::crustalTectonics::TectonicSurfaceState* tectonicSurface = nullptr,
    std::uint64_t detailSeed = defaultTectonicDetailSeed);

} // namespace derivean::engine::tectonicRelief
