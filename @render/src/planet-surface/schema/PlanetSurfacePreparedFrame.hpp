#pragma once

#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "predictive-streaming/schema/PredictiveStreamingMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Per-frame camera view, display clock, and surface/sky uniforms computed prior to geometry baking and pass encoding.
struct PlanetSurfacePreparedFrame {
    double displayTimeSeconds = 0.0;
    double planetRadiusMeters = 0.0;
    double highestReliefElevationMeters = 0.0;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t reliefBaseRevision = 0U;
    std::uint64_t landingGeneration = 0U;
    glm::dvec3 chartEastAxis{1.0, 0.0, 0.0};
    glm::dvec3 chartUpAxis{0.0, 1.0, 0.0};
    glm::dvec3 chartSouthAxis{0.0, 0.0, 1.0};
    glm::dvec3 sunDirectionWorldUnit{0.0, 1.0, 0.0};
    engine::surfaceExplorer::SurfaceExplorerView explorerView{};
    engine::predictiveStreaming::PredictiveStreamingMotion observerStreamingMotion{};
    glm::dvec3 cameraViewUp{0.0, 1.0, 0.0};
    float verticalFieldOfViewRadians = 0.0f;
    float aspectRatio = 1.0f;
    float exposureFrameDeltaSeconds = 0.0f;
    PlanetSurfaceUniforms surfaceUniforms{};
    PlanetSurfaceSkyUniforms skyUniforms{};
};

} // namespace derivean::render::world
