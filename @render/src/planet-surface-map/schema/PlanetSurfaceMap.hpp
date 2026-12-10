#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/schema/RegionalLidLoad.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/PlateBoundaryKind.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::render::world {

struct PlanetSurfaceMap {
    std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> grid;
    // Confirmed physical world-run and snapshot identity that produced these map layers.
    std::uint64_t worldRunIdentifier = 0U;
    std::uint64_t snapshotRevision = 0U;
    // Monotonic GPU display revision (advances on both physical refreshes and view-only layer switches).
    std::uint64_t visualRevision = 0U;
    std::vector<glm::vec4> emissionColors;
    PlanetSurfaceMapLayer temperature;
    PlanetSurfaceMapLayer elevation;
    PlanetSurfaceMapLayer lidLoad;
    PlanetSurfaceMapLayer geothermalHeatFlux;
    PlanetSurfaceMapLayer mantlePotentialTemperature;
    PlanetSurfaceMapLayer mantleConvection;
    PlanetSurfaceMapLayer tectonicPlates;
    PlanetSurfaceMapLayer lithosphereStress;
    // True when 42-region cooling/relief/lid-load layers were barycentrically resampled onto a different grid.
    bool regionalLayersInterpolated = false;
    // True when secular layers were barycentrically resampled from a different-resolution simulation grid.
    bool secularLayersInterpolated = false;
    // Authoritative physical horizontal mantle flow velocities (m/s) resampled onto surfaceMap.grid.
    std::vector<glm::vec3> mantleHorizontalVelocitiesMetersPerSecond;
    // Tectonic plate identifiers, rigid-body surface velocities, and boundary states projected onto surfaceMap.grid.
    std::uint32_t activeTectonicPlateCount = 0U;
    std::vector<std::uint32_t> cellPlateIdentifiers;
    std::vector<glm::vec3> tectonicPlateVelocitiesMetersPerSecond;
    std::vector<simulation::tectonicPlates::PlateBoundaryKind> tectonicEdgeBoundaryKinds;
    std::vector<float> tectonicEdgeDamages;
    std::vector<std::optional<RegionalLidLoad>> strongestLidLoads;
    // Per-cell unit world-space tangent vector (xyz) and normalized visual strength in [0, 1] (w).
    std::vector<glm::vec4> tangentVectorsAndStrengths;
    // Per-undirected-edge sRGB overlay color (xyz) and screen-space stroke weight multiplier (w, 0 = hidden).
    std::vector<glm::vec4> edgeOverlayColorsAndWeights;
};

} // namespace derivean::render::world
