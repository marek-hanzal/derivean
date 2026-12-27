#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <array>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceVolumetricTerrain {

// Shared single source of truth determining whether a planet relief supports 3D volumetric terrain rendering and
// collision (valid planetary process fields and non-molten authoritative crust).
[[nodiscard]] inline bool isVolumetricTerrainPlanetEligible(const surfaceExplorer::SurfaceRelief* relief) noexcept {
    return relief != nullptr && relief->planetaryCells &&
           surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells) &&
           relief->planetaryCells->processFields.valid && !relief->planetaryCells->hasAuthoritativeMoltenSurface;
}

// Probes 5 points (4 corners + center) across a chart-space footprint and returns true whenever consolidated polar
// sea ice touches the footprint so WALK collision, aim-teleport, and Pass-1 rendering stay in strict parity.
[[nodiscard]] inline bool footprintTouchesConsolidatedSeaIce(const surfaceExplorer::SurfaceExplorer& explorer,
                                                             const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                             double radiusMeters, glm::dvec2 minimumChartMeters,
                                                             glm::dvec2 maximumChartMeters,
                                                             double filterWidthMeters = 0.25) noexcept {
    if (!planetary.hasAuthoritativeSeaIce || !planetary.grid || !(radiusMeters > 0.0)) {
        return false;
    }
    const glm::dvec2 centerChartMeters = 0.5 * (minimumChartMeters + maximumChartMeters);
    const std::array<glm::dvec2, 5U> probePoints{{
        minimumChartMeters,
        {maximumChartMeters.x, minimumChartMeters.y},
        {minimumChartMeters.x, maximumChartMeters.y},
        maximumChartMeters,
        centerChartMeters,
    }};
    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    for (const glm::dvec2& probePoint : probePoints) {
        const VolumetricTerrainColumnContext sample = sampleVolumetricTerrainColumn(
            explorer, planetary, radiusMeters, probePoint, triangleHint, filterWidthMeters, 0.0);
        if (sample.consolidatedSeaIce) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
