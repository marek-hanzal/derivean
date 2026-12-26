#pragma once

#include "OffscreenGpuReadbackTarget.hpp"
#include "SurfaceLightingFixtures.hpp"
#include "cascade-shadows/fn/BuildCascadeShadowPlan.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <glm/gtc/quaternion.hpp>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::application::test {

inline constexpr double cascadeTestPlanetRadiusMeters = 6'371'000.0;

[[nodiscard]] inline bool isMatrixFinite(const glm::mat4& matrix) noexcept {
    for (int column = 0; column < 4; ++column) {
        for (int row = 0; row < 4; ++row) {
            if (!std::isfinite(matrix[column][row])) {
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceRelief buildFlatTestSurfaceRelief(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, glm::vec3 matteAlbedoRgb, float temperatureKelvin,
    std::uint64_t revision) {
    return buildSyntheticSurfaceRelief(explorer, cascadeTestPlanetRadiusMeters, 2.0, 128U, revision,
                                       [matteAlbedoRgb, temperatureKelvin](double, double, double& elevationMetersOut,
                                                                           float& temperatureOut,
                                                                           glm::vec3& matteAlbedoOut) {
                                           elevationMetersOut = 0.0;
                                           temperatureOut = temperatureKelvin;
                                           matteAlbedoOut = matteAlbedoRgb;
                                       });
}

[[nodiscard]] inline engine::surfaceBolides::DynamicSurfaceVoxelInstance makeTestBoulderInstance(
    double eastMeters, double elevationMeters, double southMeters, float diameterMeters,
    std::uint32_t materialSeed = 11U) noexcept {
    engine::surfaceBolides::DynamicSurfaceVoxelInstance instance{};
    instance.worldPositionMeters = {eastMeters, cascadeTestPlanetRadiusMeters + elevationMeters, southMeters};
    instance.worldOrientation = glm::quat{1.0f, 0.0f, 0.0f, 0.0f};
    instance.voxelEdgeMeters = diameterMeters;
    instance.matteAlbedoRgb = {0.26f, 0.24f, 0.22f};
    instance.temperatureKelvin = 260.0f;
    instance.materialSeed = materialSeed;
    return instance;
}

[[nodiscard]] inline render::world::PlanetSurfaceDrawOptions makeCascadeTestDrawOptions(
    float atmosphericPressureScale, std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> boulders,
    std::uint32_t depthWidthPixels = 0U, std::uint32_t depthHeightPixels = 0U) noexcept {
    render::world::PlanetSurfaceDrawOptions options{};
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.surfaceAtmosphericPressureScale = atmosphericPressureScale;
    options.atmosphericScaleHeightMeters = 8400.0f;
    options.dynamicVoxels = boulders;
    options.depthTargetWidthPixels = depthWidthPixels;
    options.depthTargetHeightPixels = depthHeightPixels;
    return options;
}

[[nodiscard]] inline bool readMeanScreenSpaceOcclusionPatch(
    render::device::GraphicsDevice& graphicsDevice, const render::world::ScreenSpaceAmbientOcclusion& occlusionService,
    int centerHalfX, int centerHalfY, int patchHalfSpan, double& meanOcclusionOut) noexcept {
    meanOcclusionOut = 1.0;
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    SDL_GPUTexture* occlusionTexture = occlusionService.filteredOcclusionTexture();
    const std::uint32_t width = occlusionService.halfWidthPixels();
    const std::uint32_t height = occlusionService.halfHeightPixels();
    if (device == nullptr || occlusionTexture == nullptr || width == 0U || height == 0U) {
        return false;
    }

    const SDL_GPUTextureFormat format = occlusionService.filteredFormat();
    std::uint32_t bytesPerTexel = 1U;
    if (format == SDL_GPU_TEXTUREFORMAT_R32_FLOAT || format == SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM) {
        bytesPerTexel = 4U;
    }
    const std::uint32_t totalBytes = width * height * bytesPerTexel;
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, totalBytes, 0U};
    SDL_GPUTransferBuffer* downloadBuffer = SDL_CreateGPUTransferBuffer(device, &transferInformation);
    if (downloadBuffer == nullptr) {
        return false;
    }

    bool succeeded = false;
    if (SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(device); commands != nullptr) {
        if (SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commands); copyPass != nullptr) {
            const SDL_GPUTextureRegion source{.texture = occlusionTexture, .w = width, .h = height, .d = 1U};
            const SDL_GPUTextureTransferInfo destination{
                .transfer_buffer = downloadBuffer,
                .pixels_per_row = width,
                .rows_per_layer = height,
            };
            SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
            SDL_EndGPUCopyPass(copyPass);
            if (SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands); fence != nullptr) {
                if (SDL_WaitForGPUFences(device, true, &fence, 1U)) {
                    if (const auto* mapped =
                            static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, downloadBuffer, false));
                        mapped != nullptr) {
                        const int startX = std::max(0, centerHalfX - patchHalfSpan);
                        const int endX = std::min(static_cast<int>(width), centerHalfX + patchHalfSpan + 1);
                        const int startY = std::max(0, centerHalfY - patchHalfSpan);
                        const int endY = std::min(static_cast<int>(height), centerHalfY + patchHalfSpan + 1);
                        double sum = 0.0;
                        std::size_t count = 0U;
                        for (int row = startY; row < endY; ++row) {
                            for (int column = startX; column < endX; ++column) {
                                const std::size_t offset =
                                    (static_cast<std::size_t>(row) * width + static_cast<std::size_t>(column)) *
                                    bytesPerTexel;
                                double sampleValue = 1.0;
                                if (format == SDL_GPU_TEXTUREFORMAT_R32_FLOAT) {
                                    float floatSample = 1.0f;
                                    std::memcpy(&floatSample, mapped + offset, sizeof(float));
                                    sampleValue = static_cast<double>(floatSample);
                                } else {
                                    sampleValue = static_cast<double>(mapped[offset]) / 255.0;
                                }
                                sum += sampleValue;
                                ++count;
                            }
                        }
                        SDL_UnmapGPUTransferBuffer(device, downloadBuffer);
                        if (count > 0U) {
                            meanOcclusionOut = sum / static_cast<double>(count);
                            succeeded = true;
                        }
                    }
                }
                SDL_ReleaseGPUFence(device, fence);
            }
        } else {
            SDL_CancelGPUCommandBuffer(commands);
        }
    }
    SDL_ReleaseGPUTransferBuffer(device, downloadBuffer);
    return succeeded;
}

[[nodiscard]] inline PresentedFrame::Surface renderSurfaceWithBoulders(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::SpaceSkyLayout& skyLayout,
    float atmosphericPressureScale, std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> boulders,
    std::uint32_t widthPixels = 320U, std::uint32_t heightPixels = 200U) {
    engine::surfaceExplorer::SurfaceChunkStream stream{};
    engine::surfaceExplorer::updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
    const auto options = makeCascadeTestDrawOptions(atmosphericPressureScale, boulders);
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    auto image =
        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                         return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer, stream,
                                              cascadeTestPlanetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                     });
    renderer.finishSubmission(static_cast<bool>(image));
    return image;
}

} // namespace derivean::application::test
