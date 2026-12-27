#pragma once

#include "OffscreenGpuReadbackTarget.hpp"
#include "VolumetricTerrainTestHelpers.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::application::test {

[[nodiscard]] inline bool drawSingleVolumetricFrame(
    render::device::GraphicsDevice& graphicsDevice, OffscreenGpuReadbackTarget& target,
    render::world::PlanetSurfaceRenderer& renderer, const render::world::SpaceSkyTextures& skyTextures,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceChunkStream& stream,
    double planetRadiusMeters, float aspectRatio, const render::world::SpaceSkyLayout& skyLayout,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::PlanetSurfaceDrawOptions& options,
    double* frameMillisecondsOut = nullptr) {
    SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commands == nullptr) {
        return false;
    }
    const auto started = std::chrono::steady_clock::now();
    const bool encoded = renderer.draw(commands, target.colorTexture(), target.depthTexture(), skyTextures, explorer,
                                       stream, planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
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
}

// Verifies camera-independent 360-degree volumetric brick planning: after warming all 360 degrees in 30-degree yaw
// steps, a second complete 360-degree pan must upload strictly 0 bytes of volumetric geometry with zero coverage drops.
[[nodiscard]] inline bool verifyVolumetricWarmPanZeroUpload(
    render::device::GraphicsDevice& graphicsDevice, OffscreenGpuReadbackTarget& target,
    render::world::PlanetSurfaceRenderer& renderer, const render::world::SpaceSkyTextures& skyTextures,
    const engine::surfaceExplorer::SurfaceExplorer& baseExplorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, std::uint32_t widthPixels, std::uint32_t heightPixels,
    const render::world::SpaceSkyLayout& skyLayout, const render::world::PlanetSurfaceDrawOptions& options) {
    engine::surfaceExplorer::SurfaceChunkStream stream{};
    engine::surfaceExplorer::updateSurfaceChunkStream(stream, baseExplorer.chartMeters, baseExplorer.altitudeMeters);
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    constexpr int panStepCount = 12;
    const auto makePannedExplorer = [&](int stepIndex) noexcept {
        auto panExplorer = baseExplorer;
        panExplorer.yawRadians = baseExplorer.yawRadians + static_cast<double>(stepIndex) * (std::numbers::pi / 6.0);
        return panExplorer;
    };

    for (int stepIndex = 0; stepIndex < panStepCount; ++stepIndex) {
        const auto panExplorer = makePannedExplorer(stepIndex);
        for (int warmupFrame = 0; warmupFrame < 80; ++warmupFrame) {
            if (!drawSingleVolumetricFrame(graphicsDevice, target, renderer, skyTextures, panExplorer, stream,
                                           planetRadiusMeters, aspectRatio, skyLayout, relief, options)) {
                return false;
            }
            if (warmupFrame >= 1 && !renderer.hasPendingProgressiveChunks() &&
                renderer.activeStaticTransitionCount() == 0U && renderer.lastStaticFallbackAncestorCount() == 0U) {
                break;
            }
        }
    }

    std::size_t baselineCoveredChunks = 0U;
    std::size_t minimumCoveredChunks = std::numeric_limits<std::size_t>::max();
    std::size_t maximumCoveredChunks = 0U;
    std::size_t maximumVolumetricUploadBytes = 0U;
    std::size_t maximumFallbackAncestors = 0U;
    bool passed = true;
    for (int stepIndex = 0; stepIndex < panStepCount; ++stepIndex) {
        const auto panExplorer = makePannedExplorer(stepIndex);
        if (!drawSingleVolumetricFrame(graphicsDevice, target, renderer, skyTextures, panExplorer, stream,
                                       planetRadiusMeters, aspectRatio, skyLayout, relief, options)) {
            return false;
        }
        const std::size_t volumetricUploadedBytes = renderer.volumetricTerrainRenderer().lastUploadedGeometryBytes();
        const std::size_t coveredChunks = renderer.volumetricCoveredStaticChunkCount();
        const std::size_t fallbackAncestors = renderer.lastStaticFallbackAncestorCount();
        if (stepIndex == 0) {
            baselineCoveredChunks = coveredChunks;
        }
        minimumCoveredChunks = std::min(minimumCoveredChunks, coveredChunks);
        maximumCoveredChunks = std::max(maximumCoveredChunks, coveredChunks);
        maximumVolumetricUploadBytes = std::max(maximumVolumetricUploadBytes, volumetricUploadedBytes);
        maximumFallbackAncestors = std::max(maximumFallbackAncestors, fallbackAncestors);
        if (volumetricUploadedBytes != 0U || coveredChunks == 0U || coveredChunks < baselineCoveredChunks) {
            std::fprintf(stderr,
                         "[volumetric-terrain] warm-pan-360 FAIL step=%d yawDegrees=%d volumetricUpload=%zuB "
                         "coveredChunks=%zu (baseline=%zu) fallbackAncestors=%zu\n",
                         stepIndex, stepIndex * 30, volumetricUploadedBytes, coveredChunks, baselineCoveredChunks,
                         fallbackAncestors);
            passed = false;
        }
    }
    std::printf("[volumetric-terrain] warm-pan-360 steps=%d coveredChunks=%zu..%zu maximumVolumetricUpload=%zuB "
                "maximumFallbackAncestors=%zu\n",
                panStepCount, minimumCoveredChunks, maximumCoveredChunks, maximumVolumetricUploadBytes,
                maximumFallbackAncestors);
    return passed && maximumVolumetricUploadBytes == 0U && minimumCoveredChunks > 0U &&
           minimumCoveredChunks == maximumCoveredChunks;
}

} // namespace derivean::application::test
