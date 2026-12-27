#include "surface-session/fn/DetectNearbyMoltenPlanetarySurface.hpp"

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <array>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::surfaceSession {

bool hasNearbyMoltenPlanetarySurface(const surfaceExplorer::SurfaceRelief* relief,
                                     const surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
                                     double solidusTemperatureKelvin) noexcept {
    if (relief == nullptr || !relief->planetaryCells || !relief->planetaryCells->grid ||
        relief->planetaryCells->cellSurfaceTemperaturesKelvin.empty() || !(planetRadiusMeters > 0.0) ||
        !(solidusTemperatureKelvin > 0.0)) {
        return false;
    }
    const auto& planetary = *relief->planetaryCells;
    const auto& temperatures = planetary.cellSurfaceTemperaturesKelvin;
    if (planetary.isUniformTemperature) {
        return static_cast<double>(temperatures.front()) > solidusTemperatureKelvin;
    }

    const glm::dvec3 groundDirection = surfaceExplorer::surfaceGroundDirection(explorer, planetRadiusMeters);
    std::uint32_t hintTriangleIndex = std::numeric_limits<std::uint32_t>::max();
    const auto probeDirectionIsMolten = [&](glm::dvec3 unitDirection) noexcept {
        const core::Vector3Double queryDirection{unitDirection.x, unitDirection.y, unitDirection.z};
        const auto location =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(*planetary.grid, queryDirection, hintTriangleIndex);
        for (const std::uint32_t vertexIndex : location.vertexCellIndices) {
            if (vertexIndex < temperatures.size() &&
                static_cast<double>(temperatures[vertexIndex]) > solidusTemperatureKelvin) {
                return true;
            }
        }
        return false;
    };
    if (probeDirectionIsMolten(groundDirection)) {
        return true;
    }

    constexpr std::array<glm::dvec2, 8U> compassUnitOffsets{{
        {1.0, 0.0},
        {-1.0, 0.0},
        {0.0, 1.0},
        {0.0, -1.0},
        {0.7071067811865476, 0.7071067811865476},
        {0.7071067811865476, -0.7071067811865476},
        {-0.7071067811865476, 0.7071067811865476},
        {-0.7071067811865476, -0.7071067811865476},
    }};
    constexpr std::array<double, 3U> horizonProbeDistancesMeters{5'000.0, 30'000.0, 100'000.0};
    for (const double probeMeters : horizonProbeDistancesMeters) {
        const double angularOffset = probeMeters / planetRadiusMeters;
        for (const glm::dvec2 offset : compassUnitOffsets) {
            const glm::dvec3 direction = glm::normalize(groundDirection + explorer.east * (offset.x * angularOffset) +
                                                        explorer.south * (offset.y * angularOffset));
            if (probeDirectionIsMolten(direction)) {
                return true;
            }
        }
    }
    return false;
}

} // namespace derivean::engine::surfaceSession
