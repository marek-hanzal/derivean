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
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <glm/geometric.hpp>
#include <string>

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
    constexpr std::uint32_t widthPixels = 1280U;
    constexpr std::uint32_t heightPixels = 720U;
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
            image ? measureSurfacePatchColor(*image, 128, 380, 1024, 280) : PatchColorStatistics{};
        const PatchColorStatistics skyStatistics =
            image ? measureSurfacePatchColor(*image, 128, 24, 1024, 140) : PatchColorStatistics{};
        const auto& meshletRenderer = surfaceRenderer.gpuTerrainMeshletRenderer();
        const auto& fluidRenderer = surfaceRenderer.gpuFluidRenderer();
        const auto& visibilityRenderer = surfaceRenderer.visibilityBufferRenderer();
        const auto& sparseSdfRenderer = surfaceRenderer.sparseSignedDistanceRenderer();
        const auto& surfelRenderer = surfaceRenderer.gpuSurfelRenderer();
        const std::size_t bandBCAndFluidGpuBytes = meshletRenderer.allocatedGpuBytes() +
                                                   visibilityRenderer.hiZAllocatedGpuBytes() +
                                                   fluidRenderer.allocatedGpuBytes();
        const bool sdfVramWithinBudget =
            sparseSdfRenderer.allocatedGpuBytes() <= render::sparseSdf::sparseSdfMaximumAllowedGpuBytes;
        const bool bandBCVramWithinBudget = bandBCAndFluidGpuBytes <= (128ULL * 1024ULL * 1024ULL);
        const bool surfelVramWithinBudget =
            surfelRenderer.allocatedGpuBytes() <= render::gpuSurfels::gpuSurfelMaximumAllowedGpuBytes;
        const bool collisionReadbackOk =
            !sparseSdfRenderer.isActiveForCurrentFrame() ||
            (sparseSdfRenderer.latestCollisionField() != nullptr && sparseSdfRenderer.latestCollisionField()->valid);
        const bool posePassed = saved && meshletRenderer.isReadyForCurrentFrame() &&
                                meshletRenderer.totalMeshletCount() > 0U && sdfVramWithinBudget &&
                                bandBCVramWithinBudget && surfelVramWithinBudget && collisionReadbackOk &&
                                groundStatistics.meanLuminance > 4.0 && skyStatistics.meanLuminance > 4.0;
        constexpr double bytesPerMegabyte = 1024.0 * 1024.0;
        std::printf(
            "[archetype-showcase] archetype=%s pose=%s saved=%s meshlets=%u(2passHiZ=%d,vram=%.2fMB,synth=%.2fms,"
            "cull=%.2fms,draw=%.2fms) hiz=(vram=%.2fMB,ms=%.2fms) "
            "fluid=(opq=%d,trn=%d,vram=%.2fMB,synth=%.2fms,cull=%.2fms,draw=%.2fms) "
            "sdf=(active=%d,bricks=%u,vram=%.2fMB,bake=%.2fms,ray=%.2fms,bubble=%d) "
            "surfels=(active=%d,bricks=%u,cap=%u,vram=%.2fMB,scatter=%.2fms,raster=%.2fms) "
            "clipmap=%.2fms draws=%zu encode=%.2fms lum=(sky=%.1f,ground=%.1f) pass=%d\n",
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
        passed &= posePassed;
    }

    const double elapsedSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    std::printf("[archetype-showcase] total elapsed=%.2fs pass=%d\n", elapsedSeconds, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
