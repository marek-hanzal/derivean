#pragma once

#include "eclipse-light/schema/EclipseGeometry.hpp"
#include "planet-surface/schema/OceanWaveFieldUniforms.hpp"
#include "surface-clipmap/schema/SurfaceClipmapUniforms.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) PlanetSurfaceUniforms {
    glm::mat4 viewProjection;
    glm::vec4 eyeMetersAndRadius;
    glm::vec4 localSunAndCellsPerSide;
    glm::vec4 solarIrradianceAndLightingOptions;
    glm::vec4 localObserverAndSolarRadiusRadians;
    glm::uvec4 surfaceGrid;        // xy: origin in cells, z: cells per meter, w: terrain pass.
    glm::uvec4 regionalGeometry{}; // x: gap offset, y: solar shadow possible, z: heightfield offset, w:
                                   // uniform/transition roofs.
    EclipseGeometry localEclipseGeometry{};
    glm::vec4 flashlightOriginOffsetAndRangeMeters{};
    glm::vec4 flashlightDirectionAndPower{};
    glm::vec4 flashlightConeAndReferenceDistance{};
    float cameraExposureScale = 0.94f;
    float linearHdrOutput = 0.0f; // > 0.5 selects linear HDR radiance output.
    float enableHeightfieldGeomorphing =
        0.0f;                       // > 0.5 enables radial 3D CDLOD vertex geomorphing using chart*.w observer.
    float isShadowDepthPass = 0.0f; // > 0.5 suppresses underwater closing skirts during directional shadow cascades.
    // x: reference initial skin/bulk temperature (kelvin), y: quiescent ambient skin temperature (kelvin),
    // z: skin cooling gate start (kelvin), w: skin cooling gate end (kelvin).
    glm::vec4 ambientMoltenSkinParameters{};
    // xyz: local Moon unit direction (east, up, south), w: dark-adapted lunar irradiance scale.
    glm::vec4 localMoonDirectionAndIrradianceScale{};
    SurfaceClipmapUniforms surfaceClipmap{};
    // xyz: observer surface footprint projectSurfaceChart(explorer.chartMeters, radiusMeters) for camera-anchored
    //      cascade blending invariant to local chart reanchoring, w: lunar eclipse umbra depth in [0.0, 1.0].
    glm::vec4 cascadeAnchorSurfacePointAndReserved{};
    AtmosphericOpticalUniforms atmosphericOptics{};
    // Orthonormal chart-to-world basis vectors (explorer east, up, south) for planetary-coherent cloud shadows.
    // w lanes pack observer (chartMeters.x, altitudeMeters, chartMeters.y) matching UpdateSurfaceChunkStream's 3D
    // metric.
    glm::vec4 chartEastWorldAndReserved{1.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 chartUpWorldAndReserved{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 chartSouthWorldAndReserved{0.0f, 0.0f, 1.0f, 0.0f};
    OceanWaveFieldUniforms oceanWaveField{};
    // x: climaticMoisture [0..1], y: climaticAridity [0..1],
    // z: local valley/basin floor reference elevation [m], w: valley haze vertical scale height [m] (0 disables haze).
    glm::vec4 surfaceWeatheringAndValleyHazeParameters{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(PlanetSurfaceUniforms) == 816U);

} // namespace derivean::render::world
