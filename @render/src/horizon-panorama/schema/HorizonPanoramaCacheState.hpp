#pragma once

#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::horizonPanorama {

// Cached observer basis, illumination signature, and 1/12-slice rolling schedule state for HorizonPanoramaRenderer.
struct HorizonPanoramaCacheState {
    bool initialized = false;
    bool pendingFullWarmup = false;
    bool fallbackResourcesInitialized = false;
    bool hasMeasuredActivePixelCount = false;

    std::uint32_t validSliceBitmask = 0U;
    std::uint32_t remainingRollingSlices = 0U;
    std::uint32_t nextSliceCursor = 0U;
    std::uint32_t measuredActivePixelCount = 0U;
    std::uint32_t lastDispatchedColumnCount = 0U;
    std::uint32_t nextReadbackSlotCursor = 0U;

    world::SurfaceFrameIdentity cachedFrameIdentity{};
    glm::vec2 cachedObserverChartMeters{0.0f, 0.0f};
    glm::vec3 cachedEyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 cachedObserverFromCenterMeters{0.0f, 6'371'000.0f, 0.0f};
    glm::vec3 cachedBasisEastUnit{1.0f, 0.0f, 0.0f};
    glm::vec3 cachedBasisUpUnit{0.0f, 1.0f, 0.0f};
    glm::vec3 cachedBasisSouthUnit{0.0f, 0.0f, 1.0f};
    float cachedPlanetRadiusMeters = 6'371'000.0f;
    float cachedObserverAltitudeMeters = 0.0f;
    float cachedMinimumElevationRadians = -0.35f;
    float cachedMaximumElevationRadians = 0.28f;

    glm::vec3 cachedSunDirectionUnit{0.0f, 1.0f, 0.0f};
    glm::vec3 cachedMoonDirectionUnit{0.0f, 1.0f, 0.0f};
    float cachedSolarIrradianceScale = 0.0f;
    float cachedLunarIrradianceScale = 0.0f;
    float cachedAtmospherePressureScale = 0.0f;
    float cachedScaleHeightMeters = 8400.0f;
    float cachedLunarEclipseUmbraDepth = 0.0f;
    std::uint32_t cachedSolarEclipseActive = 0U;
    glm::vec3 cachedEclipseMoonCenter{0.0f, 0.0f, 0.0f};
    world::AtmosphericOpticalUniforms cachedAtmosphericOptics{};
    glm::vec4 cachedAmbientMoltenSkinParameters{0.0f, 0.0f, 0.0f, 0.0f};
};

} // namespace derivean::render::horizonPanorama
