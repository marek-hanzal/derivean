#include "ArchetypeInstanceMeshVerify.hpp"
#include "ArchetypeInstanceSandboxVerify.hpp"
#include "GpuContractTests.hpp"
#include "SurfaceLightingFixtures.hpp"

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/fn/CompileTileArchetypeInstances.hpp"
#include "archetype-instances/service/ArchetypeInstanceRenderer.hpp"
#include "cascade-shadows/fn/BuildCascadeShadowPlan.hpp"
#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace render::archetypeInstances;

[[nodiscard]] bool verifyAllSixCategoriesGpuRenderAndBudget(render::device::GraphicsDevice& graphicsDevice,
                                                            const std::filesystem::path& outputDirectory) {
    using namespace engine::surfaceExplorer;
    using namespace render::visibilityBuffer;
    using namespace render::world;

    constexpr double planetRadiusMeters = 6'371'000.0;
    constexpr std::uint32_t widthPixels = 1280U;
    constexpr std::uint32_t heightPixels = 720U;
    SurfaceExplorer explorer{};
    explorer.up = {0.0, 1.0, 0.0};
    explorer.east = {1.0, 0.0, 0.0};
    explorer.south = {0.0, 0.0, 1.0};
    explorer.flying = true;
    explorer.altitudeMeters = 2.6;
    explorer.yawRadians = 0.0;
    explorer.pitchRadians = -0.26;

    const std::array<glm::vec3, 6U> categoryAlbedos{{
        {0.09f, 0.08f, 0.07f},
        {0.34f, 0.32f, 0.30f},
        {0.68f, 0.65f, 0.56f},
        {0.38f, 0.35f, 0.33f},
        {0.44f, 0.42f, 0.39f},
        {0.18f, 0.34f, 0.11f},
    }};
    const std::array<float, 6U> categoryRoughnesses{{0.76f, 0.44f, 0.78f, 0.84f, 0.40f, 0.72f}};
    const std::array<float, 6U> categoryTemperatures{{1'340.0f, 292.0f, 296.0f, 282.0f, 286.0f, 290.0f}};

    std::vector<engine::terrainArchetypes::ArchetypeInstanceRecord> records;
    records.reserve(600U);
    const auto makeWorldPoint = [&](double eastMeters, double southMeters) {
        const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(
            explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
        return core::Vector3Double{direction.x * planetRadiusMeters, direction.y * planetRadiusMeters,
                                   direction.z * planetRadiusMeters};
    };
    for (std::uint32_t categoryIndex = 0U; categoryIndex < 6U; ++categoryIndex) {
        const std::uint16_t categoryCode = static_cast<std::uint16_t>(categoryIndex + 1U);
        const double heroEast = -3.0 + 1.2 * static_cast<double>(categoryIndex);
        records.push_back({
            .positionMeters = makeWorldPoint(heroEast, -5.5),
            .normalUnit = {0.0, 1.0, 0.0},
            .scaleMeters = categoryCode == 6U ? 0.95f : 0.82f,
            .yawRadians = 0.4f * static_cast<float>(categoryIndex),
            .categoryCode = categoryCode,
            .linearAlbedoRgb = categoryAlbedos[categoryIndex],
            .roughness = categoryRoughnesses[categoryIndex],
            .temperatureKelvin = categoryTemperatures[categoryIndex],
            .deterministicSeed = 0x10000ULL + categoryIndex * 997ULL,
        });
        for (std::uint32_t index = 0U; index < 99U; ++index) {
            const double east = -45.0 + 1.5 * static_cast<double>((index * 17U + categoryIndex * 7U) % 60U);
            const double south = -10.0 - 0.85 * static_cast<double>(index);
            records.push_back({
                .positionMeters = makeWorldPoint(east, south),
                .normalUnit = {0.0, 1.0, 0.0},
                .scaleMeters = 0.45f + 0.004f * static_cast<float>(index),
                .yawRadians = 0.31f * static_cast<float>(index),
                .categoryCode = categoryCode,
                .linearAlbedoRgb = categoryAlbedos[categoryIndex],
                .roughness = categoryRoughnesses[categoryIndex],
                .temperatureKelvin = categoryTemperatures[categoryIndex],
                .deterministicSeed = 0x20000ULL + categoryIndex * 10'000ULL + index * 37ULL,
            });
        }
    }

    CompiledTileArchetypeInstances packedTile{};
    packExplicitArchetypeInstanceRecords(records, explorer, planetRadiusMeters, packedTile);
    if (packedTile.records.size() != 600U) {
        std::fprintf(stderr, "[archetype-instances] expected 600 packed records, got %zu\n", packedTile.records.size());
        return false;
    }

    ArchetypeInstanceRenderer renderer{};
    CascadeShadowRenderer shadowRenderer{};
    ScreenSpaceAmbientOcclusion occlusion{};
    VisibilityBufferRenderer visibilityRenderer{};
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    bool passed = renderer.initialize(graphicsDevice) && shadowRenderer.initialize(graphicsDevice) &&
                  occlusion.initialize(graphicsDevice) && visibilityRenderer.initialize(graphicsDevice) &&
                  visibilityRenderer.ensureResources(widthPixels, heightPixels) && depthTarget != nullptr;

    const auto explorerView = readSurfaceExplorerView(explorer, planetRadiusMeters, nullptr);
    const glm::dvec3 viewUp = glm::cross(explorerView.right, explorerView.look);
    const SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.55, 0.62, 0.56}));
    PlanetSurfaceDrawOptions options{};
    options.surfaceAtmosphericPressureScale = 1.0f;
    options.atmosphericScaleHeightMeters = 8'400.0f;
    options.liveSurfaceElapsedSeconds = 1.25;
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    const float verticalFieldOfViewRadians = 62.0f * 3.14159265f / 180.0f;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    const PlanetSurfaceUniforms uniforms =
        buildPlanetSurfaceUniforms(explorer, explorerView, viewUp, planetRadiusMeters, aspectRatio,
                                   verticalFieldOfViewRadians, skyLayout, options, 1.0f);
    const CascadeShadowFramePlan shadowPlan =
        buildCascadeShadowFramePlan(explorerView, viewUp, verticalFieldOfViewRadians, aspectRatio, uniforms);
    const VisibilityCameraFrameUniforms cameraFrameUniforms =
        buildVisibilityCameraFrameUniforms(explorerView, viewUp, verticalFieldOfViewRadians, aspectRatio, 0.06f,
                                           farPlaneMeters, widthPixels, heightPixels, std::nullopt);
    const MagmaCrustShaderUniforms emptyMagmaUniforms{};

    std::vector<double> encodeTimesMilliseconds;
    PresentedFrame::Surface showcaseImage{nullptr, SDL_DestroySurface};
    for (int frameIndex = 0; passed && frameIndex < 25; ++frameIndex) {
        const auto rendered = readGpuImage(
            graphicsDevice, widthPixels, heightPixels, {0.16f, 0.22f, 0.30f, 1.0f},
            [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                if (!renderer.uploadCompiledTileInstances(commands, packedTile, {0.0f, 0.0f}, 2.6f)) {
                    return false;
                }
                const auto recordDepth = [&](SDL_GPURenderPass* depthPass, SDL_GPUCommandBuffer* depthCommands,
                                             const PlanetSurfaceUniforms& passUniforms,
                                             SurfaceDepthPassMode mode) noexcept {
                    renderer.drawDepthOnly(depthPass, depthCommands, passUniforms, mode);
                };
                if (!shadowRenderer.renderShadowCascades(commands, shadowPlan, uniforms, recordDepth)) {
                    return false;
                }
                auto& drawRecords = visibilityRenderer.scratchDrawRecords();
                drawRecords.clear();
                VisibilityChannelBindings channelBindings{};
                const std::uint32_t firstDrawIdentifier = renderer.collectVisibilityDraws(drawRecords, channelBindings);
                if (!visibilityRenderer.uploadDrawRecords(commands, drawRecords)) {
                    return false;
                }
                SDL_GPURenderPass* visibilityPass =
                    visibilityRenderer.beginVisibilityRenderPass(commands, std::nullopt);
                if (visibilityPass == nullptr) {
                    return false;
                }
                renderer.drawVisibility(visibilityPass, commands, uniforms,
                                        visibilityRenderer.pipelines().archetypeInstanceSolidVisibilityPipeline,
                                        visibilityRenderer.pipelines().archetypeInstanceDoubleSidedVisibilityPipeline,
                                        firstDrawIdentifier);
                SDL_EndGPURenderPass(visibilityPass);

                if (!visibilityRenderer.recordSyncVisibilityDepthPass(commands, cameraFrameUniforms) ||
                    !occlusion.computeOcclusionFromVisibilityDepth(
                        commands, visibilityRenderer.visibilityDepthBuffer(), widthPixels, heightPixels, std::nullopt,
                        verticalFieldOfViewRadians, aspectRatio, 0.06f, farPlaneMeters) ||
                    !visibilityRenderer.recordResolveVisibilitySurfacePass(commands, cameraFrameUniforms, uniforms,
                                                                           channelBindings)) {
                    return false;
                }

                CascadeShadowShaderUniforms shadowUniforms = shadowPlan.shaderUniforms;
                shadowUniforms.screenOcclusionCoordinateScaleAndActive = occlusion.samplingCoordinateScaleAndActive();
                SDL_GPUColorTargetInfo colorInfo{.texture = colorTarget,
                                                 .clear_color = {0.16f, 0.22f, 0.30f, 1.0f},
                                                 .load_op = SDL_GPU_LOADOP_CLEAR,
                                                 .store_op = SDL_GPU_STOREOP_STORE};
                SDL_GPUDepthStencilTargetInfo depthInfo{.texture = depthTarget,
                                                        .clear_depth = 0.0f,
                                                        .load_op = SDL_GPU_LOADOP_CLEAR,
                                                        .store_op = SDL_GPU_STOREOP_DONT_CARE};
                SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(commands, &colorInfo, 1U, &depthInfo);
                if (pass == nullptr) {
                    return false;
                }
                visibilityRenderer.recordDeferredSurfaceShadingDraw(
                    pass, commands, cameraFrameUniforms, uniforms,
                    render::visibilityBuffer::DeferredSurfaceShadingBindings{
                        .magmaCrustUniforms = &emptyMagmaUniforms,
                        .cascadeShadowUniforms = &shadowUniforms,
                        .cascadeShadowRenderer = &shadowRenderer,
                        .screenSpaceOcclusion = &occlusion,
                    },
                    false, false);
                SDL_EndGPURenderPass(pass);
                return true;
            });
        renderer.finishSubmission(static_cast<bool>(rendered));
        shadowRenderer.finishSubmission(static_cast<bool>(rendered));
        visibilityRenderer.finishSubmission(static_cast<bool>(rendered));
        passed &= static_cast<bool>(rendered);
        if (frameIndex > 0) {
            encodeTimesMilliseconds.push_back(renderer.lastDrawEncodeMilliseconds());
        } else {
            showcaseImage = std::move(const_cast<PresentedFrame::Surface&>(rendered));
        }
    }

    if (passed && showcaseImage) {
        const std::filesystem::path outputPath = outputDirectory / "archetype_instances_six_categories_showcase.png";
        passed &= SDL_SavePNG(showcaseImage.get(), outputPath.string().c_str());
        std::ranges::sort(encodeTimesMilliseconds);
        const double medianEncodeMilliseconds = encodeTimesMilliseconds[encodeTimesMilliseconds.size() / 2U];
        const PatchColorStatistics centerStatistics = measureSurfacePatchColor(*showcaseImage, 160, 260, 960, 260);
        const bool drawBudgetPassed = renderer.activeDrawCallCount() == 6U && medianEncodeMilliseconds < 0.5 &&
                                      centerStatistics.meanLuminance > 10.0;
        std::printf("[archetype-instances] 6-category showcase saved=%s instances=%zu draws=%zu tris=%zu "
                    "medianEncode=%.3fms lum=%.1f pass=%d\n",
                    outputPath.string().c_str(), renderer.cameraVisibleInstanceCount(), renderer.activeDrawCallCount(),
                    renderer.activeTriangleCount(), medianEncodeMilliseconds, centerStatistics.meanLuminance,
                    drawBudgetPassed ? 1 : 0);
        passed &= drawBudgetPassed;
    }

    return passed;
}

} // namespace

bool verifyArchetypeInstancesGpu(render::device::GraphicsDevice& graphicsDevice) {
    const char* directoryEnvironment = std::getenv("DERIVEAN_ARCHETYPE_INSTANCE_TEST_DIR");
    const std::filesystem::path outputDirectory = (directoryEnvironment != nullptr && directoryEnvironment[0] != '\0')
                                                      ? std::filesystem::path(directoryEnvironment)
                                                      : std::filesystem::path(".out/archetype-instances-verify");
    std::filesystem::create_directories(outputDirectory);
    return verifyArchetypeInstanceMeshLibraryContracts() &&
           verifyAllSixCategoriesGpuRenderAndBudget(graphicsDevice, outputDirectory) &&
           verifySandboxPlanetArchetypeInstances(graphicsDevice, outputDirectory);
}

} // namespace derivean::application::test
