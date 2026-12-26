#include "GpuContractTests.hpp"
#include "VolumetricTerrainTestHelpers.hpp"

#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr std::uint32_t volumetricTestWidthPixels = 1280U;
constexpr std::uint32_t volumetricTestHeightPixels = 720U;

[[nodiscard]] bool renderAndMeasureVolumetricSite(
    render::device::GraphicsDevice& graphicsDevice, OffscreenGpuReadbackTarget& target,
    render::world::PlanetSurfaceRenderer& renderer, const render::world::SpaceSkyTextures& skyTextures,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, const render::world::SpaceSkyLayout& skyLayout,
    const render::world::PlanetSurfaceDrawOptions& options, bool benchmarkRealTime,
    const std::filesystem::path& auditDirectory, const char* screenshotFilename, VolumetricFrameMetrics& metricsOut,
    double& groundMeanLuminanceOut) {
    engine::surfaceExplorer::SurfaceChunkStream stream{};
    engine::surfaceExplorer::updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
    const float aspectRatio =
        static_cast<float>(volumetricTestWidthPixels) / static_cast<float>(volumetricTestHeightPixels);

    const auto drawOneFrame = [&](double* frameMillisecondsOut = nullptr) -> bool {
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commands == nullptr) {
            return false;
        }
        const auto started = std::chrono::steady_clock::now();
        const bool encoded =
            renderer.draw(commands, target.colorTexture(), target.depthTexture(), skyTextures, explorer, stream,
                          planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
        if (!encoded) {
            SDL_CancelGPUCommandBuffer(commands);
            renderer.finishSubmission(false);
            return false;
        }
        bool submitted = false;
        const bool completed = target.submitAndWait(commands, nullptr, &submitted);
        renderer.finishSubmission(submitted);
        if (frameMillisecondsOut != nullptr) {
            *frameMillisecondsOut =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        }
        return completed;
    };

    for (int warmupFrame = 0; warmupFrame < 200; ++warmupFrame) {
        if (!drawOneFrame()) {
            return false;
        }
        if (warmupFrame >= 4 && !renderer.hasPendingProgressiveChunks() &&
            renderer.activeStaticTransitionCount() == 0U) {
            break;
        }
    }
    if (!drawOneFrame()) {
        return false;
    }

    metricsOut.visibleBricks = renderer.volumetricVisibleBrickCount();
    metricsOut.residentGpuBricks = renderer.volumetricTerrainRenderer().residentGpuBrickCount();
    metricsOut.uploadedTriangles = renderer.volumetricUploadedTriangleCount();
    metricsOut.coveredStaticChunks = renderer.volumetricCoveredStaticChunkCount();
    metricsOut.remainingHeightfieldChunks = renderer.heightfieldChunkCount();
    metricsOut.allocatedGpuBytes = renderer.volumetricTerrainRenderer().allocatedGpuBytes();
    metricsOut.volumetricSteadyUploadedBytes = renderer.volumetricTerrainRenderer().lastUploadedGeometryBytes();
    metricsOut.totalSteadyUploadedBytes = renderer.lastUploadedGeometryBytes();
    metricsOut.shadowCascadesActive = renderer.lastShadowCascadesActive();

    if (benchmarkRealTime) {
        constexpr int measuredFrameCount = 24;
        std::vector<double> frameSamples;
        frameSamples.reserve(measuredFrameCount);
        for (int sampleIndex = 0; sampleIndex < measuredFrameCount; ++sampleIndex) {
            double frameMilliseconds = 0.0;
            if (!drawOneFrame(&frameMilliseconds)) {
                return false;
            }
            frameSamples.push_back(frameMilliseconds);
            metricsOut.volumetricSteadyUploadedBytes =
                std::max(metricsOut.volumetricSteadyUploadedBytes,
                         renderer.volumetricTerrainRenderer().lastUploadedGeometryBytes());
            metricsOut.totalSteadyUploadedBytes =
                std::max(metricsOut.totalSteadyUploadedBytes, renderer.lastUploadedGeometryBytes());
        }
        std::ranges::sort(frameSamples);
        metricsOut.medianMilliseconds = frameSamples[frameSamples.size() / 2U];
        metricsOut.framesPerSecond =
            metricsOut.medianMilliseconds > 0.0 ? (1000.0 / metricsOut.medianMilliseconds) : 0.0;
    }

    auto readbackSurface =
        readGpuImage(graphicsDevice, volumetricTestWidthPixels, volumetricTestHeightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                         return renderer.draw(commands, colorTarget, target.depthTexture(), skyTextures, explorer,
                                              stream, planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                     });
    renderer.finishSubmission(static_cast<bool>(readbackSurface));
    if (!readbackSurface) {
        return false;
    }
    groundMeanLuminanceOut = measureSurfacePatchColor(*readbackSurface, 160, 420, 960, 240).meanLuminance;
    if (screenshotFilename != nullptr) {
        saveVolumetricAuditPng(readbackSurface, auditDirectory, screenshotFilename);
    }
    return true;
}

[[nodiscard]] bool verifyCooledMultiBiomeVolumetricSites(render::device::GraphicsDevice& graphicsDevice,
                                                         OffscreenGpuReadbackTarget& target,
                                                         render::world::PlanetSurfaceRenderer& renderer,
                                                         const render::world::SpaceSkyTextures& skyTextures,
                                                         const std::filesystem::path& auditDirectory) {
    PlanetControl cooledPlanet;
    const engine::planetRun::Configuration cooledConfiguration{
        .seed = 42U, .surfaceRefinements = 3U, .stepCount = 4568U, .targetStep = 4568U, .mixingAmplitude = 0.08};
    if (!cooledPlanet.start(cooledConfiguration) || !waitVolumetricPlanetPaused(cooledPlanet, 120)) {
        std::fprintf(stderr, "[volumetric-terrain] Failed to evolve cooled 4.568 Gyr planet\n");
        return false;
    }
    const auto snapshot = cooledPlanet.read().snapshot;
    const auto relief = snapshot ? engine::surfaceExplorer::prepareSurfaceRelief(*snapshot) : nullptr;
    if (!snapshot || !relief || !relief->planetaryCells) {
        return false;
    }

    const double planetRadiusMeters = snapshot->reference.meanSurfaceRadiusMeters;
    const glm::dvec3 sunDirectionUnit = glm::normalize(glm::dvec3{0.72, 0.34, 0.60});
    const auto sites = selectVolumetricAuditSites(*snapshot, *relief->planetaryCells, sunDirectionUnit);
    const auto skyLayout = makeDirectionalSunSkyLayout(sunDirectionUnit);
    const auto progressiveOptions =
        makeVolumetricDrawOptions(*snapshot, volumetricTestWidthPixels, volumetricTestHeightPixels, true);

    bool passed = true;
    for (std::size_t siteIndex = 0U; siteIndex < sites.size(); ++siteIndex) {
        const VolumetricAuditSite& site = sites[siteIndex];
        if (!site.found) {
            continue;
        }
        renderer.setSurfaceLandingGeneration(siteIndex + 1U);
        const auto explorer =
            makeLandedVolumetricExplorer(site.directionUnit, site.altitudeMeters, site.yawRadians, site.pitchRadians);
        const bool benchmarkSite = (siteIndex == 0U || siteIndex == 3U);
        VolumetricFrameMetrics metrics{};
        double groundLuminance = 0.0;
        const std::string screenshotFileName = std::string(site.identifier) + ".png";
        const bool rendered = renderAndMeasureVolumetricSite(
            graphicsDevice, target, renderer, skyTextures, explorer, *relief, planetRadiusMeters, skyLayout,
            progressiveOptions, benchmarkSite, auditDirectory, screenshotFileName.c_str(), metrics, groundLuminance);
        const double allocatedMegabytes = static_cast<double>(metrics.allocatedGpuBytes) / (1024.0 * 1024.0);
        std::printf("[volumetric-terrain] site=%s bricks=%zu (resident=%zu) triangles=%zu coveredChunks=%zu "
                    "heightfieldChunks=%u vram=%.2fMB volumetricSteadyUpload=%zuB totalSteadyUpload=%zuB shadows=%d "
                    "groundLuminance=%.1f median=%.2fms (%.1f FPS)\n",
                    site.identifier, metrics.visibleBricks, metrics.residentGpuBricks, metrics.uploadedTriangles,
                    metrics.coveredStaticChunks, metrics.remainingHeightfieldChunks, allocatedMegabytes,
                    metrics.volumetricSteadyUploadedBytes, metrics.totalSteadyUploadedBytes,
                    metrics.shadowCascadesActive ? 1 : 0, groundLuminance, metrics.medianMilliseconds,
                    metrics.framesPerSecond);
        passed &= rendered && metrics.visibleBricks > 0U && metrics.uploadedTriangles > 0U &&
                  metrics.coveredStaticChunks > 0U && metrics.volumetricSteadyUploadedBytes == 0U &&
                  metrics.totalSteadyUploadedBytes == 0U && metrics.shadowCascadesActive && groundLuminance > 10.0;
        if (benchmarkSite) {
            passed &= (metrics.medianMilliseconds > 0.0 && metrics.medianMilliseconds < 16.6);
        }
    }
    return passed;
}

[[nodiscard]] bool verifyYearZeroMagmaIsolation(render::device::GraphicsDevice& graphicsDevice,
                                                OffscreenGpuReadbackTarget& target,
                                                render::world::PlanetSurfaceRenderer& renderer,
                                                const render::world::SpaceSkyTextures& skyTextures) {
    PlanetControl magmaPlanet;
    const engine::planetRun::Configuration magmaConfiguration{
        .seed = 42U, .surfaceRefinements = 3U, .stepCount = 4568U, .targetStep = 0U, .mixingAmplitude = 0.08};
    if (!magmaPlanet.start(magmaConfiguration) || !waitVolumetricPlanetPaused(magmaPlanet, 60)) {
        return false;
    }
    const auto snapshot = magmaPlanet.read().snapshot;
    const auto relief = snapshot ? engine::surfaceExplorer::prepareSurfaceRelief(*snapshot) : nullptr;
    if (!snapshot || !relief) {
        return false;
    }
    const double planetRadiusMeters = snapshot->reference.meanSurfaceRadiusMeters;
    const auto skyLayout = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.72, 0.55, 0.42}));
    const auto options =
        makeVolumetricDrawOptions(*snapshot, volumetricTestWidthPixels, volumetricTestHeightPixels, false);
    renderer.setSurfaceLandingGeneration(99U);
    const auto explorer = makeLandedVolumetricExplorer(glm::normalize(glm::dvec3{0.2, 0.9, 0.35}), 6.0, 0.25, -0.25);
    VolumetricFrameMetrics magmaMetrics{};
    double magmaLuminance = 0.0;
    const bool rendered = renderAndMeasureVolumetricSite(graphicsDevice, target, renderer, skyTextures, explorer,
                                                         *relief, planetRadiusMeters, skyLayout, options, false, {},
                                                         nullptr, magmaMetrics, magmaLuminance);
    std::printf("[volumetric-terrain] year0-magma-isolation bricks=%zu coveredChunks=%zu groundLuminance=%.1f\n",
                magmaMetrics.visibleBricks, magmaMetrics.coveredStaticChunks, magmaLuminance);
    return rendered && magmaMetrics.visibleBricks == 0U && magmaMetrics.coveredStaticChunks == 0U &&
           magmaMetrics.uploadedTriangles == 0U;
}

} // namespace

bool verifyVolumetricTerrainGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyVolumetricVertexPackingRoundTrip()) {
        std::fprintf(stderr, "[volumetric-terrain] 32-byte GPU vertex packing round-trip FAILED\n");
        return false;
    }
    std::printf("[volumetric-terrain] 32-byte vertex packing round-trip PASS\n");

    const char* auditEnvironment = std::getenv("DERIVEAN_VOLUMETRIC_AUDIT_DIR");
    const std::filesystem::path auditDirectory =
        (auditEnvironment != nullptr && auditEnvironment[0] != '\0') ? std::filesystem::path(auditEnvironment) : "";
    OffscreenGpuReadbackTarget target;
    render::world::PlanetSurfaceRenderer renderer;
    render::world::SpaceSkyTextures skyTextures;
    const bool ready = target.initialize(graphicsDevice, volumetricTestWidthPixels, volumetricTestHeightPixels, true) &&
                       renderer.initialize(graphicsDevice) && skyTextures.initialize(graphicsDevice);
    const bool passed =
        ready && verifyCooledMultiBiomeVolumetricSites(graphicsDevice, target, renderer, skyTextures, auditDirectory) &&
        verifyYearZeroMagmaIsolation(graphicsDevice, target, renderer, skyTextures);
    skyTextures.release();
    renderer.release();
    target.release();
    return passed;
}

} // namespace derivean::application::test
