#include "CascadeShadowsAndOcclusionBudgetProbe.hpp"
#include "CascadeShadowsAndOcclusionTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <glm/gtc/matrix_access.hpp>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

[[nodiscard]] bool verifyCascadePlanTexelSnappingAndCasterSelection() {
    using namespace engine::surfaceExplorer;
    using namespace render::world;

    constexpr float verticalFieldOfView = 62.0f * std::numbers::pi_v<float> / 180.0f;
    constexpr float aspectRatio = 16.0f / 9.0f;
    const auto baseExplorer = makeTestSurfaceExplorer(true, 8.0, 0.0, -0.35);
    const glm::dvec3 daySun =
        glm::normalize(baseExplorer.east * 0.72 + baseExplorer.up * 0.65 + baseExplorer.south * 0.24);
    const auto daySky = makeDirectionalSunSkyLayout(daySun);
    const auto nightMoonSky =
        makeNightMoonSkyLayout(glm::normalize(baseExplorer.up * 0.75 + baseExplorer.east * 0.66),
                               -glm::normalize(baseExplorer.up * 0.75 + baseExplorer.east * 0.66), 384'400'000.0);
    const auto darkNightSky = makeDirectionalSunSkyLayout(-baseExplorer.up);

    const auto buildPlanForPose = [&](const SurfaceExplorer& poseExplorer, const SpaceSkyLayout& skyLayout) {
        const auto view = readSurfaceExplorerView(poseExplorer, cascadeTestPlanetRadiusMeters, nullptr);
        const glm::dvec3 viewUp = glm::cross(view.right, view.look);
        const PlanetSurfaceUniforms uniforms = buildPlanetSurfaceUniforms(
            poseExplorer, view, viewUp, cascadeTestPlanetRadiusMeters, aspectRatio, verticalFieldOfView, skyLayout, {});
        return buildCascadeShadowFramePlan(view, viewUp, verticalFieldOfView, aspectRatio, uniforms);
    };

    const CascadeShadowFramePlan referencePlan = buildPlanForPose(baseExplorer, daySky);
    const CascadeShadowFramePlan moonPlan = buildPlanForPose(baseExplorer, nightMoonSky);
    const CascadeShadowFramePlan darkPlan = buildPlanForPose(baseExplorer, darkNightSky);
    if (!referencePlan.shadowPassActive ||
        std::abs(referencePlan.shaderUniforms.activeAndBlendParameters.y - 1.0f) > 0.01f ||
        !moonPlan.shadowPassActive || std::abs(moonPlan.shaderUniforms.activeAndBlendParameters.y - 2.0f) > 0.01f ||
        darkPlan.shadowPassActive || darkPlan.shaderUniforms.activeAndBlendParameters.x > 0.5f) {
        return false;
    }

    const glm::dvec3 fixedLandmarkChartMeters{6.25, 1.5, -4.75};
    const auto referenceView = readSurfaceExplorerView(baseExplorer, cascadeTestPlanetRadiusMeters, nullptr);
    std::array<glm::vec2, cascadeShadowLayerCount> referenceLandmarkTexels{};
    for (std::uint32_t layer = 0U; layer < cascadeShadowLayerCount; ++layer) {
        if (!isMatrixFinite(referencePlan.shaderUniforms.lightViewProjectionMatrices[layer])) {
            return false;
        }
        const glm::vec4 clip = referencePlan.shaderUniforms.lightViewProjectionMatrices[layer] *
                               glm::vec4(glm::vec3(fixedLandmarkChartMeters - referenceView.eyeMeters), 1.0f);
        referenceLandmarkTexels[layer] =
            glm::vec2{0.5f * clip.x + 0.5f, 0.5f - 0.5f * clip.y} * static_cast<float>(cascadeShadowMapResolution);
    }

    constexpr std::array<double, 6U> yawAngles{0.0, 0.55, 1.42, 2.38, 3.71, 5.18};
    constexpr std::array<glm::dvec2, 4U> translations{{{0.0, 0.0}, {0.13, -0.09}, {3.41, 2.17}, {-11.8, 7.6}}};
    double maximumTexelFractionalError = 0.0;
    for (const double yaw : yawAngles) {
        for (const glm::dvec2 offset : translations) {
            auto movedExplorer = baseExplorer;
            movedExplorer.yawRadians = yaw;
            movedExplorer.pitchRadians = -0.20 - 0.12 * std::sin(yaw);
            movedExplorer.chartMeters = offset;
            const auto movedView = readSurfaceExplorerView(movedExplorer, cascadeTestPlanetRadiusMeters, nullptr);
            const CascadeShadowFramePlan movedPlan = buildPlanForPose(movedExplorer, daySky);
            if (!movedPlan.shadowPassActive) {
                return false;
            }
            for (std::uint32_t layer = 0U; layer < cascadeShadowLayerCount; ++layer) {
                if (!isMatrixFinite(movedPlan.shaderUniforms.lightViewProjectionMatrices[layer])) {
                    return false;
                }
                // Rotation-invariant bounding radius & texel size must be bit-identical across all poses.
                if (movedPlan.boundingSphereRadiiMeters[layer] != referencePlan.boundingSphereRadiiMeters[layer] ||
                    movedPlan.worldUnitsPerTexel[layer] != referencePlan.worldUnitsPerTexel[layer]) {
                    return false;
                }
                const double unitsPerTexel = movedPlan.worldUnitsPerTexel[layer];
                const double snappedRatioX = movedPlan.snappedLightCentersMeters[layer].x / unitsPerTexel;
                const double snappedRatioY = movedPlan.snappedLightCentersMeters[layer].y / unitsPerTexel;
                if (std::abs(snappedRatioX - std::round(snappedRatioX)) > 1.0e-5 ||
                    std::abs(snappedRatioY - std::round(snappedRatioY)) > 1.0e-5) {
                    return false;
                }
                // A fixed world landmark must shift by an EXACT integer number of shadow-map texels (zero swimming).
                const glm::vec4 movedClip = movedPlan.shaderUniforms.lightViewProjectionMatrices[layer] *
                                            glm::vec4(glm::vec3(fixedLandmarkChartMeters - movedView.eyeMeters), 1.0f);
                const glm::vec2 movedTexels = glm::vec2{0.5f * movedClip.x + 0.5f, 0.5f - 0.5f * movedClip.y} *
                                              static_cast<float>(cascadeShadowMapResolution);
                const glm::vec2 deltaTexels = movedTexels - referenceLandmarkTexels[layer];
                const double fractionalErrorX = std::abs(deltaTexels.x - std::round(deltaTexels.x));
                const double fractionalErrorY = std::abs(deltaTexels.y - std::round(deltaTexels.y));
                maximumTexelFractionalError =
                    std::max(maximumTexelFractionalError, std::max(fractionalErrorX, fractionalErrorY));
            }
        }
    }

    const bool texelLocked = maximumTexelFractionalError < 0.005;
    std::printf("[cascade-shadows-and-occlusion] plan-invariance texelError=%.6f "
                "unitsPerTexel=(%.4f,%.4f,%.4f,%.4f) m\n",
                maximumTexelFractionalError, referencePlan.worldUnitsPerTexel[0], referencePlan.worldUnitsPerTexel[1],
                referencePlan.worldUnitsPerTexel[2], referencePlan.worldUnitsPerTexel[3]);
    return texelLocked;
}

[[nodiscard]] bool verifyDirectionalCascadeShadowCasting(render::device::GraphicsDevice& graphicsDevice,
                                                         render::world::PlanetSurfaceRenderer& renderer,
                                                         const render::world::SpaceSkyTextures& skyTextures) {
    // Camera sits west of a 5 m boulder on a completely flat plain (clipmap horizon shadow = 1.0 everywhere),
    // so the dark cast shadow directly west of the boulder comes 100% from the 3-cascade directional shadow map.
    const auto explorer = makeTestSurfaceExplorer(true, 8.5, 0.0, -1.52, {-2.2, 0.0});
    const auto flatPlainRelief = buildFlatTestSurfaceRelief(explorer, {0.36f, 0.34f, 0.32f}, 260.0f, 901U);

    const double sunElevationRadians = 28.0 * std::numbers::pi / 180.0;
    const glm::dvec3 lowEastSun =
        explorer.east * std::cos(sunElevationRadians) + explorer.up * std::sin(sunElevationRadians);
    const auto daySky = makeDirectionalSunSkyLayout(lowEastSun);
    const auto darkNightSky = makeDirectionalSunSkyLayout(-explorer.up);

    const std::array<engine::surfaceBolides::DynamicSurfaceVoxelInstance, 1U> castingBoulder{
        makeTestBoulderInstance(3.2, 2.4, 0.0, 5.2f, 3U),
    };
    const auto unshadowedBaseline =
        renderSurfaceWithBoulders(graphicsDevice, renderer, skyTextures, explorer, flatPlainRelief, daySky, 1.0f, {});
    const bool dayCascadesActive = renderer.lastShadowCascadesActive();
    const auto boulderShadowedFrame = renderSurfaceWithBoulders(graphicsDevice, renderer, skyTextures, explorer,
                                                                flatPlainRelief, daySky, 1.0f, castingBoulder);
    const auto darkNightFrame = renderSurfaceWithBoulders(graphicsDevice, renderer, skyTextures, explorer,
                                                          flatPlainRelief, darkNightSky, 1.0f, castingBoulder);
    const bool nightCascadesSkipped = !renderer.lastShadowCascadesActive();
    if (!unshadowedBaseline || !boulderShadowedFrame || !darkNightFrame) {
        return false;
    }

    const auto sunlitPatch = measureSurfacePatchColor(*unshadowedBaseline, 140, 82, 40, 36);
    const auto shadowedPatch = measureSurfacePatchColor(*boulderShadowedFrame, 140, 82, 40, 36);
    const auto unshadowedEdgePatch = measureSurfacePatchColor(*boulderShadowedFrame, 140, 10, 40, 24);
    const bool shadowDarkensDirectSun =
        sunlitPatch.meanLuminance > 65.0 && shadowedPatch.meanLuminance < sunlitPatch.meanLuminance * 0.55;
    const bool ambientSkyPreserved = shadowedPatch.meanLuminance > 12.0;
    const bool unshadowedOutsideBoulder = unshadowedEdgePatch.meanLuminance > sunlitPatch.meanLuminance * 0.85;
    std::printf("[cascade-shadows-and-occlusion] directional-shadow sunlit=%.2f shadowed=%.2f outside=%.2f "
                "dayActive=%d nightSkipped=%d\n",
                sunlitPatch.meanLuminance, shadowedPatch.meanLuminance, unshadowedEdgePatch.meanLuminance,
                dayCascadesActive ? 1 : 0, nightCascadesSkipped ? 1 : 0);
    return dayCascadesActive && nightCascadesSkipped && shadowDarkensDirectSun && ambientSkyPreserved &&
           unshadowedOutsideBoulder;
}

[[nodiscard]] bool verifyScreenSpaceOcclusionAndMagmaInvariance(render::device::GraphicsDevice& graphicsDevice,
                                                                render::world::PlanetSurfaceRenderer& renderer,
                                                                const render::world::SpaceSkyTextures& skyTextures) {
    const auto explorer = makeTestSurfaceExplorer(true, 6.0, 0.0, -1.55, {0.0, 0.0});
    const auto coldPlainRelief = buildFlatTestSurfaceRelief(explorer, {0.42f, 0.42f, 0.42f}, 260.0f, 921U);
    const auto hotMagmaRelief = buildFlatTestSurfaceRelief(explorer, {0.42f, 0.42f, 0.42f}, 1800.0f, 922U);
    const auto darkNightSky = makeDirectionalSunSkyLayout(-explorer.up);

    // Ring of 4 boulders around (0, 0) resting on the flat floor leaving a clear ~1.7 m unobstructed center pocket
    // (zero boulder overlap on the center magma patch while boulder walls sit inside the 1.6 m horizon march radius).
    const std::array<engine::surfaceBolides::DynamicSurfaceVoxelInstance, 4U> pocketBoulders{{
        makeTestBoulderInstance(1.95, 1.05, 0.0, 2.2f, 1U),
        makeTestBoulderInstance(-1.95, 1.05, 0.0, 2.2f, 2U),
        makeTestBoulderInstance(0.0, 1.05, 1.95, 2.2f, 3U),
        makeTestBoulderInstance(0.0, 1.05, -1.95, 2.2f, 4U),
    }};

    const auto openPlainFrame = renderSurfaceWithBoulders(graphicsDevice, renderer, skyTextures, explorer,
                                                          coldPlainRelief, darkNightSky, 0.0f, {}, 320U, 200U);
    double openPlainOcclusion = 0.0;
    const bool readOpenSucceeded = readMeanScreenSpaceOcclusionPatch(
        graphicsDevice, renderer.screenSpaceAmbientOcclusion(), 80, 50, 8, openPlainOcclusion);

    const auto creviceFrame =
        renderSurfaceWithBoulders(graphicsDevice, renderer, skyTextures, explorer, coldPlainRelief, darkNightSky, 0.0f,
                                  pocketBoulders, 320U, 200U);
    double creviceOcclusion = 1.0;
    const bool readCreviceSucceeded = readMeanScreenSpaceOcclusionPatch(
        graphicsDevice, renderer.screenSpaceAmbientOcclusion(), 80, 50, 6, creviceOcclusion);

    const auto openMagmaFrame = renderSurfaceWithBoulders(graphicsDevice, renderer, skyTextures, explorer,
                                                          hotMagmaRelief, darkNightSky, 0.0f, {}, 320U, 200U);
    const auto pocketMagmaFrame =
        renderSurfaceWithBoulders(graphicsDevice, renderer, skyTextures, explorer, hotMagmaRelief, darkNightSky, 0.0f,
                                  pocketBoulders, 320U, 200U);
    if (!openPlainFrame || !creviceFrame || !openMagmaFrame || !pocketMagmaFrame || !readOpenSucceeded ||
        !readCreviceSucceeded) {
        return false;
    }

    const auto openColor = measureSurfacePatchColor(*openPlainFrame, 152, 92, 16, 16);
    const auto creviceColor = measureSurfacePatchColor(*creviceFrame, 152, 92, 16, 16);
    const auto openMagmaColor = measureSurfacePatchColor(*openMagmaFrame, 154, 94, 12, 12);
    const auto pocketMagmaColor = measureSurfacePatchColor(*pocketMagmaFrame, 154, 94, 12, 12);

    const bool openPlainBright = openPlainOcclusion > 0.94;
    const bool creviceDarkened = creviceOcclusion < 0.85 && creviceColor.meanLuminance < openColor.meanLuminance * 0.90;
    const double magmaDelta = std::abs(pocketMagmaColor.meanLuminance - openMagmaColor.meanLuminance);
    const bool magmaEmissionUnattenuated = openMagmaColor.meanLuminance > 140.0 && magmaDelta < 3.0;
    std::printf("[cascade-shadows-and-occlusion] screen-occlusion openOcclusion=%.4f creviceOcclusion=%.4f "
                "openLuminance=%.2f creviceLuminance=%.2f openMagma=%.2f pocketMagma=%.2f magmaDelta=%.3f\n",
                openPlainOcclusion, creviceOcclusion, openColor.meanLuminance, creviceColor.meanLuminance,
                openMagmaColor.meanLuminance, pocketMagmaColor.meanLuminance, magmaDelta);
    return openPlainBright && creviceDarkened && magmaEmissionUnattenuated;
}

} // namespace

bool verifyCascadeShadowsAndOcclusionGpu(render::device::GraphicsDevice& graphicsDevice) {
    render::world::PlanetSurfaceRenderer renderer;
    render::world::SpaceSkyTextures skyTextures;
    if (!renderer.initialize(graphicsDevice) || !skyTextures.initialize(graphicsDevice)) {
        skyTextures.release();
        renderer.release();
        return false;
    }

    bool passed = true;
    passed &= verifyCascadePlanTexelSnappingAndCasterSelection();
    passed &= verifyDirectionalCascadeShadowCasting(graphicsDevice, renderer, skyTextures);
    passed &= verifyScreenSpaceOcclusionAndMagmaInvariance(graphicsDevice, renderer, skyTextures);
    passed &= verifyRealTime1280x720FrameBudget(graphicsDevice, renderer, skyTextures);

    skyTextures.release();
    renderer.release();
    return passed;
}

} // namespace derivean::application::test
