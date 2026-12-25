#pragma once

#include "surface-relief/schema/SurfaceOpticalProperties.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceRockFormations {

// Authoritative CPU 3D dual-contoured rock-formation tile mesh shared identically by GPU rendering and Jolt collision.
// roofOcclusion follows PlanetSurface.frag.slang: 0.0 = unoccluded open sky, 1.0 = deeply occluded under overhang.
struct RockFormationTileMesh {
    std::vector<glm::dvec3> chartPositionsMeters;
    std::vector<glm::vec3> unitNormalsChart;
    std::vector<glm::vec3> matteAlbedoRgb;
    std::vector<float> roofOcclusion;
    std::vector<float> surfaceTemperatureKelvin;
    std::vector<surfaceExplorer::SurfaceOpticalProperties> opticalProperties;
    std::vector<std::uint32_t> triangleIndices;
    glm::dvec2 tileOriginChartMeters{};
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    double maximumOverhangHeightAboveFloorMeters = 0.0;
    float strikeEastChart = 1.0f;
    float strikeSouthChart = 0.0f;
    float strikeCoherence = 0.0f;
    float beddingDipRadians = 0.0f;
    float sedimentaryBeddingWeight = 0.0f;
    float columnarBasaltWeight = 0.0f;
    float metamorphicFoliationWeight = 0.0f;
    float evaporitePolygonsWeight = 0.0f;

    [[nodiscard]] bool hasGeometry() const noexcept {
        return !chartPositionsMeters.empty() && triangleIndices.size() >= 3U;
    }
};

} // namespace derivean::engine::surfaceRockFormations
