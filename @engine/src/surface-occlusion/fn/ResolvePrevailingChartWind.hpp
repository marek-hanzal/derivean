#pragma once

#include "multiscale-field/fn/EvaluatePlanetaryCirculationWind.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-occlusion/constant/SurfaceOcclusionConstants.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceOcclusion {

// Resolves the authoritative prevailing surface wind velocity [m/s] expressed in the active SurfaceExplorer chart frame
// (east = +X, up = +Y, south = +Z), gated cleanly to zero on airless bodies.
[[nodiscard]] inline glm::dvec3 resolvePrevailingChartWindMetersPerSecond(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::SurfaceRelief* relief,
    double planetRadiusMeters, double atmosphericPressureScale, std::uint64_t fallbackPlanetSeed = 0U) noexcept {
    if (!std::isfinite(atmosphericPressureScale) || atmosphericPressureScale <= minimumAtmosphericWindPressureScale) {
        return {0.0, 0.0, 0.0};
    }
    const double safeRadiusMeters = planetRadiusMeters > 1.0 ? planetRadiusMeters : 6'371'000.0;
    const glm::dvec3 rawDirection = explorer.up + explorer.east * (explorer.chartMeters.x / safeRadiusMeters) +
                                    explorer.south * (explorer.chartMeters.y / safeRadiusMeters);
    const double rawLength = glm::length(rawDirection);
    const glm::dvec3 unitDirection =
        (std::isfinite(rawLength) && rawLength > 1.0e-9) ? (rawDirection / rawLength) : explorer.up;
    const core::Vector3Double sphereNormal{unitDirection.x, unitDirection.y, unitDirection.z};

    core::Vector3Double sphereEast{};
    core::Vector3Double sphereNorth{};
    core::computeLocalEastNorthTangents(sphereNormal, sphereEast, sphereNorth);
    const glm::dvec3 eastWorld{sphereEast.coordinateX, sphereEast.coordinateY, sphereEast.coordinateZ};
    const glm::dvec3 northWorld{sphereNorth.coordinateX, sphereNorth.coordinateY, sphereNorth.coordinateZ};

    glm::dvec3 worldWindMetersPerSecond{0.0, 0.0, 0.0};
    bool resolvedFromPlanetaryField = false;

    if (relief != nullptr && relief->planetaryCells != nullptr &&
        surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells) &&
        relief->planetaryCells->grid != nullptr) {
        const auto& planetary = *relief->planetaryCells;
        const auto& surfaceWind = planetary.processFields.surfaceWind;
        if (!surfaceWind.windEastMetersPerSecond.empty() && !surfaceWind.windNorthMetersPerSecond.empty()) {
            const std::uint32_t cellIndex = world::voronoiSphere::locateVoronoiCell(*planetary.grid, sphereNormal);
            if (cellIndex < surfaceWind.windEastMetersPerSecond.size() &&
                cellIndex < surfaceWind.windNorthMetersPerSecond.size()) {
                const double eastComponent = static_cast<double>(surfaceWind.windEastMetersPerSecond[cellIndex]);
                const double northComponent = static_cast<double>(surfaceWind.windNorthMetersPerSecond[cellIndex]);
                if (std::isfinite(eastComponent) && std::isfinite(northComponent)) {
                    worldWindMetersPerSecond = eastWorld * eastComponent + northWorld * northComponent;
                    resolvedFromPlanetaryField = true;
                }
            }
        }
    }

    if (!resolvedFromPlanetaryField) {
        const std::uint64_t seed =
            (relief != nullptr && relief->planetaryCells != nullptr && relief->planetaryCells->planetSeed != 0U)
                ? relief->planetaryCells->planetSeed
                : fallbackPlanetSeed;
        const multiscaleField::PlanetaryCirculationWindSample sample =
            multiscaleField::evaluatePlanetaryCirculationWind(sphereNormal, seed);
        worldWindMetersPerSecond =
            glm::dvec3{sample.prevailingWindTangent.coordinateX, sample.prevailingWindTangent.coordinateY,
                       sample.prevailingWindTangent.coordinateZ} *
            sample.prevailingWindSpeedMetersPerSecond;
    }

    const double pressureCoupling = std::clamp(std::pow(atmosphericPressureScale, 0.25), 0.0, 1.0);
    worldWindMetersPerSecond *= pressureCoupling;
    return {
        glm::dot(worldWindMetersPerSecond, explorer.east),
        glm::dot(worldWindMetersPerSecond, explorer.up),
        glm::dot(worldWindMetersPerSecond, explorer.south),
    };
}

} // namespace derivean::engine::surfaceOcclusion
