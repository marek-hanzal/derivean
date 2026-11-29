#pragma once

#include <glm/glm.hpp>

#include <array>
#include <cstdint>

namespace derivean::render {

inline constexpr uint32_t MaxCubeLevels = 16;
inline constexpr uint32_t MaxLavaLights = 8;

// Layout mirror of `Volcano.VolcanoGpu`. Positions are in uncurved render space.
struct alignas(16) VolcanoGpu {
    glm::vec4 vent{};        // xyz = vent floor, w = vent radius m
    glm::vec4 column{};      // x = height m, y = stem optical depth, z = vent temperature K, w = light intensity * m²
    glm::vec4 bend{};        // xy = offset of the stem axis at the top, zw = ash advection direction
    glm::vec4 umbrella{};    // xyz = center, w = radius m
    glm::vec4 cloud{};       // xyz = center, w = radius m
    glm::vec4 optics{};      // x = umbrella half-thickness m, y = its optical depth; z/w = the same for detached ash
    glm::vec4 blast{};       // x = ejecta radius m, y = opening envelope, z = rising stem base m, w = shared ash source
};
static_assert(sizeof(VolcanoGpu) == 7 * 16);

// Exact std140 / Slang layout mirror of `Atmosphere.SkyUniforms`.
struct alignas(16) SkyUniforms {
    glm::vec4 sunDirAndEclipse{};
    glm::vec4 moonDirAndIllum{};
    glm::vec4 moonSunwardAndUmbra{};
    glm::vec4 sunLightAndExp{};
    glm::vec4 sunDiscAndPlain{};
    glm::vec4 skyZenithAndScale{};
    glm::vec4 skyHorizonAndAlt{};
    glm::vec4 skyGlowAndRadius{};
    glm::vec4 skyAmbientAndSea{};
    glm::vec4 skySideAndTime{};
    glm::vec4 skyAntiAndBright{};
    glm::vec4 groundLightAndVeil{};
    glm::vec4 airClean{};
    glm::vec4 airHaze{};
    glm::vec4 airHazeSpectrum{};
    glm::vec4 airVeilColor{};
    glm::vec4 j2000X{};
    glm::vec4 j2000Y{};
    glm::vec4 j2000Z{};
    glm::vec4 auroraParams{};
    glm::vec4 flashOrigin{};
    glm::vec4 flashDir{};
    glm::vec4 flashCone{};
    VolcanoGpu volcano{};
    glm::vec4 meltPlace{};   // xyz = uncurved atlas origin, w = cell metres (0 inactive)
    glm::vec4 meltShape{};   // xy = atlas dimensions, zw = mean horizontal velocity
    std::array<glm::vec4, MaxLavaLights> lavaLightPosition{}; // xyz = emitter centre, w = footprint radius
    std::array<glm::vec4, MaxLavaLights> lavaLightRadiance{}; // rgb = visible radiance, w unused
    glm::vec4 lavaLightMeta{}; // x = active sources, y = primordial surface Kelvin, z = light bounds radius squared
};
static_assert(sizeof(SkyUniforms) == (33 + 2 * MaxLavaLights) * 16);

struct alignas(16) SkyVertUniforms {
    glm::mat4 invViewProj{1.0f};
};

struct alignas(16) StarVertUniforms {
    glm::mat4 viewProj{1.0f};
    glm::vec4 viewportAndScale{};
    glm::vec4 j2000X{};
    glm::vec4 j2000Y{};
    glm::vec4 j2000Z{};
    std::array<glm::vec4, 7> planetDirMag{}; // xyz = ENU unit dir, w = visual magnitude V (99 = inactive)
    std::array<glm::vec4, 7> planetColor{};  // rgb = B-V linear color, w = starCount
};

struct alignas(16) StarGpuData {
    glm::vec4 dirAndMag{};
    glm::vec4 colorAndSeed{};
};

struct alignas(16) LevelRowGpu {
    glm::vec4 ownMinAndEdge{};
    glm::vec4 ownMaxAndPad{};
    glm::vec4 innerMinAndZero{};
    glm::vec4 innerMaxAndYEdge{};
};

struct alignas(16) CubeUniforms {
    glm::mat4 viewProj{1.0f};
    glm::mat4 view{1.0f};
    glm::vec4 eyeAndRadius{};
    glm::vec4 anchorAndTime{};
    glm::vec4 grainAnchor{};
    glm::vec4 scaleAndClip{};
    std::array<LevelRowGpu, MaxCubeLevels> levels{};
};

struct alignas(16) ShadowVertUniforms {
    glm::mat4 lightViewProj{1.0f};
    glm::vec4 anchorAndScale{};
    glm::vec4 extra{};
    LevelRowGpu row{};
};

struct alignas(16) ShadowFragUniforms {
    std::array<glm::mat4, 4> lightViewProj{};
    glm::vec4 cascadeSplits{48.0f, 220.0f, 1200.0f, 6500.0f};
    glm::vec4 shadowParams{1.0f / 2048.0f, 0.0018f, 1.0f, 0.0f};
    glm::vec4 cloudPlace0{}; // xy = centreXZ (render space), z = span m (0 = inactive), w = plane Y (render space)
    glm::vec4 cloudPlace1{};
    glm::vec4 cloudBeyond{1.0f, 1.0f, 1.0f, 0.0f}; // x = sun cloud trans, y = moon cloud trans, z = aurora cloud trans, w = overhead cover
    glm::vec4 snowPlace{};   // xy = fract offset on snow grid, zw = wrapped floor cell (cx0, cz0)
    glm::vec4 snowGrid{};    // x = 1/cell, y = cells, z = active [0/1], w = seaLevel in render space
    glm::vec4 shoreGrid{};   // xy = flow originXZ in render space, z = 1/span (1/m), w = active [0/1]
    glm::vec4 shoreWave{};   // x = instantaneous seaWaterY in render space (m), y = significantHeight m, z = time s, w = windSpeed m/s
};

struct alignas(16) PaletteUniforms {
    std::array<glm::vec4, 64> colors{};
};

struct alignas(16) WaveCompGpu {
    glm::vec4 dirAmpK{};     // x = dirX, y = dirZ, z = amplitude m, w = k (2*pi/wavelength)
    glm::vec4 speedPhase{};  // x = speed m/s, y = phase rad
};

struct alignas(16) WaveImpulseGpu {
    glm::vec4 origTimeAmp{}; // xy = originXZ (world), z = startTime s, w = amplitude m
    glm::vec4 wlSpdDamp{};   // x = wavelength m, y = speed m/s, z = damping 1/m, w = kind
};

struct alignas(16) TsunamiGpu {
    glm::vec4 pulse{}; // x = age (s) at eye, y = period (s), z = amplitude (m), w = reference depth (m)
    glm::vec4 slowness{}; // xy = projected travel-time gradient in s/m
};

// Exact std140 mirror of `WaterWaves.WaveUniforms` (shared by Water.vert, Water.frag, and Underwater.frag).
struct alignas(16) WaveUniforms {
    glm::vec4 meta{};        // x = time s, y = tide+surge m, z = windSpeed m/s, w = seaLevel world m
    glm::vec4 stats{};       // x = significantHeight m, y = dominantPeriod s, z = rainIntensity, w = impulseCount
    glm::vec4 absorption{0.36f, 0.055f, 0.018f, 0.0f};
    glm::vec4 scatter{0.0016f, 0.014f, 0.032f, 0.0f};
    glm::vec4 freshAbsorption{};
    glm::vec4 freshScatter{};
    glm::vec4 origin{};      // xyz = renderOrigin world m, w = eyeDepthCenter m (>0 underwater)
    glm::vec4 camFwdNear{};  // xyz = camera forward unit dir, w = nearPlane m
    glm::vec4 screenInv{};   // xy = 1/fullW, 1/fullH, zw = tan half horizontal/vertical FOV
    glm::vec4 flowGrid{};    // xy = flow originXZ (world m), z = 1/span (1/m)
    glm::vec4 flowMeta{};    // x = gridSize (64), y = flowActive [0/1], z = fetchMeters, w = unused
    std::array<WaveCompGpu, 6> comps{};
    std::array<WaveImpulseGpu, 8> impulses{};
    glm::vec4 tsunamiOrigin{}; // xy = eye XZ (m), z = projected tsunami count
    std::array<TsunamiGpu, 8> tsunamis{};
    glm::vec4 voxelWaveBox{};  // xy = active inner voxel-wave minXZ (world m), z = 1/span (1/m), w = active [0/1]
    glm::vec4 outerWaveBox{};  // xy = active outer voxel-wave minXZ (world m), z = 1/span (1/m), w = active [0/1]
};
static_assert(sizeof(WaveUniforms) == 58 * 16);

struct alignas(16) UnderwaterUniforms {
    glm::vec4 camRight{};    // xyz = camera right, w = tanHalfFovX
    glm::vec4 camUp{};       // xyz = camera up, w = tanHalfFovY
    glm::vec4 camFwd{};      // xyz = camera forward, w = nearPlane m
    glm::vec4 eyeWorld{};    // xyz = eye world m, w = aspect
    glm::vec4 renderOrigin{};// xyz = renderOrigin world m, w = unused
    glm::vec4 waterMeta{};   // x = flatVoxelWaterY (-1e9 if none), y = eyeDepthCenter m, z = waveTime s, w = waterMode (0/1/2)
    glm::vec4 blurMeta{};    // x = diveBlur, y = emergeBlur, z = aspect, w = rayGain
    glm::vec4 shoreInfo{};   // x = bedDepth m, y = saline, w = hasShore [0/1]
    glm::vec4 auroraUnder{}; // rgb = aurora underwater tint, w = strength
};

struct alignas(16) ComposeUniforms {
    glm::vec4 sunScreen{};
    glm::vec4 ocularState{};
    glm::vec4 sunColorAndSize{};
    glm::vec4 screenSize{};
    glm::vec4 depthParams{}; // x = nearPlane, y = halfW, z = halfH, w = cloudsActive [0/1]
    glm::vec4 giParams{};    // x = refLum, y = plain [0/1], z = aoActive [0/1], w = unused
};

} // namespace derivean::render
