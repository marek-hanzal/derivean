#include "GpuContractTests.hpp"
#include "SurfaceLightingFixtures.hpp"
#include "TerrainArchetypeShowcaseFixtures.hpp"

#include "atmosphere-state/schema/PlanetAtmosphereState.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <glm/geometric.hpp>
#include <string>
#include <vector>

namespace derivean::application::test {

bool runTerrainArchetypeShowcaseGpu(render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine::surfaceExplorer;
    using namespace render::world;

    const auto started = std::chrono::steady_clock::now();
    const char* archetypeEnvironment = std::getenv("DERIVEAN_SHOWCASE_ARCHETYPE");
    const std::string archetypeName =
        (archetypeEnvironment != nullptr && archetypeEnvironment[0] != '\0') ? archetypeEnvironment : "smoke";
    const char* directoryEnvironment = std::getenv("DERIVEAN_SHOWCASE_DIR");
    const std::filesystem::path outputDirectory = (directoryEnvironment != nullptr && directoryEnvironment[0] != '\0')
                                                      ? std::filesystem::path(directoryEnvironment)
                                                      : std::filesystem::path(".out/archetype-showcase");
    std::filesystem::create_directories(outputDirectory);

    SurfaceExplorer explorer{};
    explorer.up = glm::normalize(glm::dvec3{0.60, 0.48, 0.64});
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    explorer.flying = true;

    const ShowcaseArchetypeFixture fixture = buildShowcaseReliefForArchetype(archetypeName, explorer);
    SpaceSkyTextures skyTextures{};
    PlanetSurfaceRenderer surfaceRenderer{};
    const auto readOptionalPositiveUint = [](const char* environmentName, std::uint32_t defaultValue) noexcept {
        const char* rawValue = std::getenv(environmentName);
        if (rawValue == nullptr || rawValue[0] == '\0') {
            return defaultValue;
        }
        const long parsed = std::strtol(rawValue, nullptr, 10);
        return parsed > 0L ? static_cast<std::uint32_t>(parsed) : defaultValue;
    };
    const std::uint32_t widthPixels = readOptionalPositiveUint("DERIVEAN_SHOWCASE_WIDTH", 1280U);
    const std::uint32_t heightPixels = readOptionalPositiveUint("DERIVEAN_SHOWCASE_HEIGHT", 720U);
    const std::uint32_t benchmarkFrames = readOptionalPositiveUint("DERIVEAN_SHOWCASE_BENCH_FRAMES", 0U);
    if (!skyTextures.initialize(graphicsDevice) || !surfaceRenderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[archetype-showcase] failed initializing renderer or sky textures\n");
        return false;
    }

    simulation::atmosphereState::PlanetAtmosphereState earthAtmosphere{};
    earthAtmosphere.surfacePressurePascals = 101'325.0;
    earthAtmosphere.nitrogenPartialPressurePascals = 78'084.0;
    earthAtmosphere.oxygenPartialPressurePascals = 20'946.0;
    earthAtmosphere.waterVaporPartialPressurePascals = 1'200.0;
    earthAtmosphere.carbonDioxidePartialPressurePascals = 40.0;
    earthAtmosphere.meanMolarMassKilogramsPerMole = 0.02896;
    earthAtmosphere.scaleHeightMeters = 8'400.0;
    earthAtmosphere.ozoneColumnDobsonUnits = 300.0;
    earthAtmosphere.steamSaturationFraction = 0.42;
    const AtmosphericOpticalUniforms earthOptics =
        computeAtmosphericOpticalUniformsFromPlanet(earthAtmosphere, 9.81, 290.0);

    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        std::fprintf(stderr, "[archetype-showcase] failed preparing 1280x720 depth target\n");
        return false;
    }

    PlanetSurfaceDrawOptions drawOptions{};
    drawOptions.allowProgressiveChunkStreaming = false;
    drawOptions.surfaceAtmosphericPressureScale = 1.0f;
    drawOptions.atmosphericScaleHeightMeters = 8'400.0f;
    drawOptions.atmosphericOptics = earthOptics;
    drawOptions.exposureAdaptationDeltaSeconds = 0.0f;
    drawOptions.depthTargetWidthPixels = widthPixels;
    drawOptions.depthTargetHeightPixels = heightPixels;
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);

    bool passed = !fixture.poses.empty();
    for (const ShowcaseCameraPose& pose : fixture.poses) {
        explorer.chartMeters = pose.chartMeters;
        explorer.altitudeMeters = pose.altitudeMeters;
        explorer.yawRadians = pose.yawRadians;
        explorer.pitchRadians = pose.pitchRadians;

        const glm::dvec3 sunDirectionWorld =
            glm::normalize(explorer.east * pose.sunDirectionLocal.x + explorer.up * pose.sunDirectionLocal.y +
                           explorer.south * pose.sunDirectionLocal.z);
        const SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout(sunDirectionWorld);
        PresentedFrame::Surface image{nullptr, SDL_DestroySurface};
        for (int passIndex = 0; passIndex < 2; ++passIndex) {
            image = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                                 [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                     return surfaceRenderer.draw(commands, colorTarget, depthTarget, skyTextures,
                                                                 explorer, fixture.planetRadiusMeters, aspectRatio,
                                                                 skyLayout, &fixture.relief, drawOptions);
                                 });
            surfaceRenderer.finishSubmission(static_cast<bool>(image));
        }
        const std::filesystem::path outputPath = outputDirectory / (archetypeName + "_" + pose.suffix + ".png");
        const bool saved = image && SDL_SavePNG(image.get(), outputPath.string().c_str());
        const PatchColorStatistics groundStatistics =
            image ? measureSurfacePatchColor(
                        *image, static_cast<int>(widthPixels / 10U), static_cast<int>(heightPixels * 53U / 100U),
                        static_cast<int>(widthPixels * 8U / 10U), static_cast<int>(heightPixels * 39U / 100U))
                  : PatchColorStatistics{};
        const PatchColorStatistics skyStatistics =
            image ? measureSurfacePatchColor(
                        *image, static_cast<int>(widthPixels / 10U), static_cast<int>(heightPixels * 3U / 100U),
                        static_cast<int>(widthPixels * 8U / 10U), static_cast<int>(heightPixels * 19U / 100U))
                  : PatchColorStatistics{};
        double benchmarkMedianMilliseconds = 0.0;
        if (benchmarkFrames > 0U) {
            const SDL_GPUTextureCreateInfo targetInfo{
                .type = SDL_GPU_TEXTURETYPE_2D,
                .format = graphicsDevice.swapchainFormat(),
                .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
                .width = widthPixels,
                .height = heightPixels,
                .layer_count_or_depth = 1U,
                .num_levels = 1U,
                .sample_count = SDL_GPU_SAMPLECOUNT_1,
            };
            SDL_GPUTexture* benchmarkTarget = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &targetInfo);
            if (benchmarkTarget != nullptr) {
                std::vector<double> samplesMilliseconds;
                samplesMilliseconds.reserve(benchmarkFrames);
                for (std::uint32_t frameIndex = 0U; frameIndex < benchmarkFrames + 4U; ++frameIndex) {
                    const auto frameStarted = std::chrono::steady_clock::now();
                    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                    if (commandBuffer == nullptr) {
                        break;
                    }
                    const bool drawn = surfaceRenderer.draw(commandBuffer, benchmarkTarget, depthTarget, skyTextures,
                                                            explorer, fixture.planetRadiusMeters, aspectRatio,
                                                            skyLayout, &fixture.relief, drawOptions);
                    SDL_GPUFence* fence = drawn ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
                    if (fence != nullptr) {
                        SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
                        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
                        surfaceRenderer.finishSubmission(true);
                    } else {
                        if (!drawn) {
                            SDL_CancelGPUCommandBuffer(commandBuffer);
                        }
                        surfaceRenderer.finishSubmission(false);
                        break;
                    }
                    if (frameIndex >= 4U) {
                        samplesMilliseconds.push_back(
                            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameStarted)
                                .count());
                    }
                }
                SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), benchmarkTarget);
                if (!samplesMilliseconds.empty()) {
                    std::sort(samplesMilliseconds.begin(), samplesMilliseconds.end());
                    benchmarkMedianMilliseconds = samplesMilliseconds[samplesMilliseconds.size() / 2U];
                }
            }
        }
        const auto& adaptiveRenderer = surfaceRenderer.adaptiveTerrainRenderer();
        const auto& meshletRenderer = surfaceRenderer.gpuTerrainMeshletRenderer();
        const auto& fluidRenderer = surfaceRenderer.gpuFluidRenderer();
        const auto& visibilityRenderer = surfaceRenderer.visibilityBufferRenderer();
        const auto& sparseSdfRenderer = surfaceRenderer.sparseSignedDistanceRenderer();
        const auto& surfelRenderer = surfaceRenderer.gpuSurfelRenderer();
        const std::size_t bandBCAndFluidGpuBytes = adaptiveRenderer.allocatedGpuBytes() +
                                                   visibilityRenderer.hiZAllocatedGpuBytes() +
                                                   fluidRenderer.allocatedGpuBytes();
        const bool sdfVramWithinBudget =
            sparseSdfRenderer.allocatedGpuBytes() <= terrain::sparseSdf::sparseSdfMaximumAllowedGpuBytes;
        const bool bandBCVramWithinBudget = bandBCAndFluidGpuBytes <= (192ULL * 1024ULL * 1024ULL);
        const bool surfelVramWithinBudget =
            surfelRenderer.allocatedGpuBytes() <= render::gpuSurfels::gpuSurfelMaximumAllowedGpuBytes;
        const bool collisionReadbackOk =
            !sparseSdfRenderer.isActiveForCurrentFrame() ||
            (sparseSdfRenderer.latestCollisionField() != nullptr && sparseSdfRenderer.latestCollisionField()->valid);
        const bool posePassed = saved && adaptiveRenderer.isReadyForCurrentFrame() &&
                                surfaceRenderer.visibleChunkCount() > 0U && sdfVramWithinBudget &&
                                bandBCVramWithinBudget && surfelVramWithinBudget && collisionReadbackOk &&
                                groundStatistics.meanLuminance > 4.0 && skyStatistics.meanLuminance > 4.0;
        constexpr double bytesPerMegabyte = 1024.0 * 1024.0;
        std::printf(
            "[archetype-showcase] archetype=%s pose=%s saved=%s meshlets=%u(2passHiZ=%d,vram=%.2fMB,synth=%.2fms,"
            "cull=%.2fms,draw=%.2fms) hiz=(vram=%.2fMB,ms=%.2fms) "
            "fluid=(opq=%d,trn=%d,vram=%.2fMB,synth=%.2fms,cull=%.2fms,draw=%.2fms) "
            "sdf=(active=%d,bricks=%u,vram=%.2fMB,bake=%.2fms,ray=%.2fms,bubble=%d) "
            "surfels=(active=%d,bricks=%u,cap=%u,vram=%.2fMB,scatter=%.2fms,raster=%.2fms) "
            "clipmap=%.2fms draws=%zu encode=%.2fms lum=(sky=%.1f,ground=%.1f) pass=%d",
            archetypeName.c_str(), pose.suffix, outputPath.string().c_str(), meshletRenderer.totalMeshletCount(),
            meshletRenderer.usedTwoPassHiZThisFrame() ? 1 : 0,
            static_cast<double>(meshletRenderer.allocatedGpuBytes()) / bytesPerMegabyte,
            meshletRenderer.lastSynthesisEncodeMilliseconds(), meshletRenderer.lastCullEncodeMilliseconds(),
            meshletRenderer.lastDrawEncodeMilliseconds(),
            static_cast<double>(visibilityRenderer.hiZAllocatedGpuBytes()) / bytesPerMegabyte,
            visibilityRenderer.lastHiZBuildEncodeMilliseconds(), fluidRenderer.hasDrawableOpaqueFluid() ? 1 : 0,
            fluidRenderer.hasDrawableTranslucentFluid() ? 1 : 0,
            static_cast<double>(fluidRenderer.allocatedGpuBytes()) / bytesPerMegabyte,
            fluidRenderer.lastSynthesisEncodeMilliseconds(), fluidRenderer.lastCullEncodeMilliseconds(),
            fluidRenderer.lastDrawEncodeMilliseconds(), sparseSdfRenderer.isActiveForCurrentFrame() ? 1 : 0,
            sparseSdfRenderer.activeBrickCount(),
            static_cast<double>(sparseSdfRenderer.allocatedGpuBytes()) / bytesPerMegabyte,
            sparseSdfRenderer.lastBakeEncodeMilliseconds(), sparseSdfRenderer.lastRaymarchEncodeMilliseconds(),
            collisionReadbackOk ? 1 : 0, surfelRenderer.isActiveForCurrentFrame() ? 1 : 0,
            surfelRenderer.activeBrickCount(), surfelRenderer.maximumActiveSurfelCapacity(),
            static_cast<double>(surfelRenderer.allocatedGpuBytes()) / bytesPerMegabyte,
            surfelRenderer.lastScatterEncodeMilliseconds(), surfelRenderer.lastRasterEncodeMilliseconds(),
            surfaceRenderer.lastClipmapUpdateMilliseconds(), surfaceRenderer.activeTerrainDrawCallCount(),
            surfaceRenderer.lastGpuEncodeMilliseconds(), skyStatistics.meanLuminance, groundStatistics.meanLuminance,
            posePassed ? 1 : 0);
        if (benchmarkMedianMilliseconds > 0.0) {
            std::printf(" bench%ux%u=(median=%.2fms,fps=%.1f)", widthPixels, heightPixels, benchmarkMedianMilliseconds,
                        1000.0 / benchmarkMedianMilliseconds);
        }
        std::printf("\n");
        passed &= posePassed;
    }

    const double elapsedSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    std::printf("[archetype-showcase] total elapsed=%.2fs pass=%d\n", elapsedSeconds, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
