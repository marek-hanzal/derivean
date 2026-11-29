#pragma once

#include <glm/glm.hpp>

#include <array>
#include <cstdint>

namespace derivean::render {

inline constexpr uint32_t MaxCubeLevels = 16;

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
};
static_assert(sizeof(SkyUniforms) == 23 * 16);

struct alignas(16) SkyVertUniforms {
    glm::mat4 invViewProj{1.0f};
};

struct alignas(16) StarVertUniforms {
    glm::mat4 viewProj{1.0f};
    glm::vec4 viewportAndScale{};
    glm::vec4 j2000X{};
    glm::vec4 j2000Y{};
    glm::vec4 j2000Z{};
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
    glm::vec4 cloudBeyond{1.0f, 0.0f, 0.0f, 0.0f}; // x = fallback transmittance beyond far map
};

struct alignas(16) PaletteUniforms {
    std::array<glm::vec4, 64> colors{};
};

struct alignas(16) WaveCompGpu {
    glm::vec4 dirAmpLen{};
    glm::vec4 spdSteepPh{};
};

struct alignas(16) WaveUniforms {
    glm::vec4 meta{};
    glm::vec4 absorption{0.36f, 0.055f, 0.018f, 0.0f};
    glm::vec4 scatter{0.0016f, 0.014f, 0.032f, 0.0f};
    std::array<WaveCompGpu, 6> comps{};
};

struct alignas(16) ComposeUniforms {
    glm::vec4 sunScreen{};
    glm::vec4 ocularState{};
    glm::vec4 sunColorAndSize{};
    glm::vec4 screenSize{};
    glm::vec4 depthParams{}; // x = nearPlane, y = halfW, z = halfH, w = cloudsActive [0/1]
    std::array<glm::vec4, 6> bleach{};
};

} // namespace derivean::render
