#pragma once

#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "tectonic-relief/schema/PlanetaryTectonicRelief.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <memory>
#include <span>

namespace derivean::engine::tectonicRelief {

// Builds deterministic per-Voronoi-edge tectonic landform descriptors and volume-conserving volcanic edifice
// descriptors strictly from authoritative PlanetaryMorphologyMemory and optional live TectonicSurfaceState.
// Zero procedural noise, zero periodic waves, and zero fabricated features without recorded physical history.
[[nodiscard]] std::shared_ptr<const PlanetaryTectonicRelief> buildPlanetaryTectonicRelief(
    const world::voronoiSphere::VoronoiSphereGrid& grid, double referenceRadiusMeters,
    std::span<const double> columnElevationsMeters, std::span<const double> columnIronFractions,
    std::span<const double> columnLiquidFractions,
    const simulation::crustalTectonics::PlanetaryMorphologyMemory* morphologyMemory = nullptr,
    const simulation::crustalTectonics::TectonicSurfaceState* tectonicSurface = nullptr);

} // namespace derivean::engine::tectonicRelief
