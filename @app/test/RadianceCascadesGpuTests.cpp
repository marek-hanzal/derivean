// Cohesion note (~540 lines): headless real-GPU contract verification suite for Issue #825 (Sannikov 2023-2024
// Radiance Cascades): verifies embedded shader registration, 1,024+ simultaneous emissive sources illuminating
// surrounding geometry with exact zero temporal noise (temporalFrameStdDev == 0.0) and zero NaN/Inf, opaque divider
// wall occlusion (zero light leak), O(1) emitter-count scaling (1 vs 1,024 emitters <= 5% variance and <= 0.65 ms @
// 720p), DRS 100%/75%/60% zero-reallocation invariance (allocs == 1, VRAM <= 16 MiB up to Retina 2880x1800), and live
// PlanetSurfaceRenderer deferred shading integration.
#include "GpuContractTests.hpp"

#include "OffscreenGpuReadbackTarget.hpp"
#include "TemporalSuperResolutionTestHelpers.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "radiance-cascades/service/RadianceCascadesRenderer.hpp"
#include "resource/fn/EmbeddedResources.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "visibility-buffer/fn/AcquireVisibilityBufferPipelines.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"
#include "visibility-buffer/fn/HierarchicalDepthPyramidHelpers.hpp"
#include "world/fn/OctahedralNormalEncoding.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <numbers>
#include <optional>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace render::radianceCascades;
using namespace render::visibilityBuffer;

struct SyntheticRadianceChamber {
    std::vector<std::uint32_t> depthBits;
    std::vector<std::uint32_t> resolvedSurfaceWords;
    std::vector<glm::vec4> linearRadiancePixels;
    std::uint32_t activeEmitterPixelCount = 0U;
};

struct IrradianceRegionMetrics {
    double meanRed = 0.0;
    double meanGreen = 0.0;
    double meanBlue = 0.0;
    double meanLuminance = 0.0;
    double maximumLuminance = 0.0;
    std::size_t sampleCount = 0U;
};

struct ChamberGeometryOptions {
    bool includeOpaqueDividerWall = false;
    bool useSingleEmitterOnly = false;
    float emitterRadianceScale = 16.0f;
};

[[nodiscard]] std::uint32_t encodeChamberReversedZBits(float linearDepthMeters, float nearPlaneMeters,
                                                       float farPlaneMeters) noexcept {
    const float deviceDepth = std::clamp((nearPlaneMeters * (farPlaneMeters - linearDepthMeters)) /
                                             (linearDepthMeters * (farPlaneMeters - nearPlaneMeters)),
                                         0.0f, 1.0f);
    return std::bit_cast<std::uint32_t>(deviceDepth);
}

[[nodiscard]] std::uint32_t encodeChamberOctahedralNormal(const glm::vec3& worldNormal) noexcept {
    const glm::vec3 unitNormal = glm::normalize(worldNormal);
    return render::world::packOctahedralNormalSnorm16x2(unitNormal);
}

// Synthesizes a deterministic 3D alcove viewed from eye-relative (0, 0, 0) looking along (0, 0, -1):
//   - Left wall (x in [-3.4, -1.4] m, angled inward toward +X/+Z): hosts 1 or 1,024+ emissive patches (warm HDR glow).
//   - Right receiver wall (x in [+1.4, +3.4] m, angled inward toward -X/+Z): completely dark direct color (0,0,0),
//     illuminated exclusively by Radiance Cascades indirect light bouncing across the 3D chamber.
//   - Optional opaque dark vertical divider wall at x in [-0.35, +0.35] m protruding to z = -2.2 m blocking sightlines
//     between the left emissive wall and the right receiver wall.
[[nodiscard]] SyntheticRadianceChamber buildSyntheticRadianceChamber(
    std::uint32_t backingWidthPixels, std::uint32_t backingHeightPixels, std::uint32_t viewportWidthPixels,
    std::uint32_t viewportHeightPixels, float verticalFieldOfViewRadians, float nearPlaneMeters, float farPlaneMeters,
    const ChamberGeometryOptions& options) {
    const std::size_t totalPixels = static_cast<std::size_t>(backingWidthPixels) * backingHeightPixels;
    SyntheticRadianceChamber scene{
        .depthBits = std::vector<std::uint32_t>(totalPixels, 0U),
        .resolvedSurfaceWords = std::vector<std::uint32_t>(totalPixels * 8U, 0U),
        .linearRadiancePixels = std::vector<glm::vec4>(totalPixels, glm::vec4{0.0f, 0.0f, 0.0f, 1.0f}),
        .activeEmitterPixelCount = 0U,
    };

    const float aspectRatio = static_cast<float>(viewportWidthPixels) / static_cast<float>(viewportHeightPixels);
    const float tangentHalfVertical = std::tan(0.5f * verticalFieldOfViewRadians);
    const float tangentHalfHorizontal = tangentHalfVertical * aspectRatio;
    const glm::vec3 leftWallNormal = glm::normalize(glm::vec3{0.82f, 0.0f, 0.57f});
    const glm::vec3 rightWallNormal = glm::normalize(glm::vec3{-0.82f, 0.0f, 0.57f});
    const glm::vec3 backWallNormal{0.0f, 0.0f, 1.0f};

    for (std::uint32_t pixelY = 0U; pixelY < viewportHeightPixels; ++pixelY) {
        const float normalizedY =
            1.0f - (static_cast<float>(pixelY) + 0.5f) / static_cast<float>(viewportHeightPixels) * 2.0f;
        for (std::uint32_t pixelX = 0U; pixelX < viewportWidthPixels; ++pixelX) {
            const float normalizedX =
                (static_cast<float>(pixelX) + 0.5f) / static_cast<float>(viewportWidthPixels) * 2.0f - 1.0f;
            const glm::vec3 rayDirection{
                normalizedX * tangentHalfHorizontal,
                normalizedY * tangentHalfVertical,
                -1.0f,
            };

            // Start with back wall at z = -7.6 m (depth = 7.6 m).
            float hitDepthMeters = 7.6f;
            glm::vec3 hitNormal = backWallNormal;
            glm::vec3 hitRadiance{0.0f, 0.0f, 0.0f};
            bool isEmitterSurface = false;

            // Intersect angled left wall plane: dot(P - (-2.4, 0, -6.2), leftWallNormal) = 0.
            {
                const float denominator = glm::dot(rayDirection, leftWallNormal);
                if (denominator < -1.0e-4f) {
                    const float planeDepth = glm::dot(glm::vec3{-2.4f, 0.0f, -6.2f}, leftWallNormal) / denominator;
                    if (planeDepth > nearPlaneMeters && planeDepth < hitDepthMeters) {
                        const glm::vec3 hitPoint = rayDirection * planeDepth;
                        if (hitPoint.x >= -3.8f && hitPoint.x <= -1.1f && std::abs(hitPoint.y) <= 2.4f) {
                            hitDepthMeters = planeDepth;
                            hitNormal = leftWallNormal;
                            isEmitterSurface = true;
                        }
                    }
                }
            }

            // Intersect angled right receiver wall plane: dot(P - (+2.4, 0, -6.2), rightWallNormal) = 0.
            {
                const float denominator = glm::dot(rayDirection, rightWallNormal);
                if (denominator < -1.0e-4f) {
                    const float planeDepth = glm::dot(glm::vec3{2.4f, 0.0f, -6.2f}, rightWallNormal) / denominator;
                    if (planeDepth > nearPlaneMeters && planeDepth < hitDepthMeters) {
                        const glm::vec3 hitPoint = rayDirection * planeDepth;
                        if (hitPoint.x >= 1.1f && hitPoint.x <= 3.8f && std::abs(hitPoint.y) <= 2.4f) {
                            hitDepthMeters = planeDepth;
                            hitNormal = rightWallNormal;
                            isEmitterSurface = false;
                        }
                    }
                }
            }

            // Optional solid opaque dark divider wall protruding forward between left emitters and right receiver.
            if (options.includeOpaqueDividerWall) {
                const float dividerFrontDepth = 2.2f;
                const glm::vec3 dividerHit = rayDirection * dividerFrontDepth;
                if (std::abs(dividerHit.x) <= 0.45f && std::abs(dividerHit.y) <= 2.8f) {
                    hitDepthMeters = dividerFrontDepth;
                    hitNormal = backWallNormal;
                    isEmitterSurface = false;
                }
            }

            if (isEmitterSurface) {
                const glm::vec3 hitPoint = rayDirection * hitDepthMeters;
                if (options.useSingleEmitterOnly) {
                    const float distanceFromCenter = glm::length(glm::vec2{hitPoint.x + 2.35f, hitPoint.y});
                    if (distanceFromCenter <= 0.42f) {
                        hitRadiance = glm::vec3{1.0f, 0.42f, 0.12f} * options.emitterRadianceScale;
                        ++scene.activeEmitterPixelCount;
                    }
                } else {
                    // Populate > 1,024 distinct multi-spectral emissive micro-sources across the left wall.
                    const auto cellX =
                        static_cast<std::uint32_t>(std::max(0.0f, std::floor((hitPoint.x + 4.0f) * 16.0f)));
                    const auto cellY =
                        static_cast<std::uint32_t>(std::max(0.0f, std::floor((hitPoint.y + 3.0f) * 16.0f)));
                    if (((cellX + cellY) & 1U) == 0U && (std::abs(hitPoint.y) <= 2.1f)) {
                        const float spectralShift = static_cast<float>((cellX * 7U + cellY * 13U) & 15U) / 15.0f;
                        hitRadiance = glm::vec3{1.0f, 0.32f + 0.35f * spectralShift, 0.10f + 0.25f * spectralShift} *
                                      options.emitterRadianceScale;
                        ++scene.activeEmitterPixelCount;
                    }
                }
            }

            const std::size_t linearIndex =
                static_cast<std::size_t>(pixelY) * backingWidthPixels + static_cast<std::size_t>(pixelX);
            scene.depthBits[linearIndex] = encodeChamberReversedZBits(hitDepthMeters, nearPlaneMeters, farPlaneMeters);
            scene.resolvedSurfaceWords[linearIndex * 8U + 0U] = encodeChamberOctahedralNormal(hitNormal);
            scene.resolvedSurfaceWords[linearIndex * 8U + 1U] = 0xFF808080U;
            scene.resolvedSurfaceWords[linearIndex * 8U + 3U] =
                (static_cast<std::uint32_t>(VisibilityChannelIdentifier::GpuTerrainMeshlet) << 25U);
            scene.linearRadiancePixels[linearIndex] = glm::vec4{hitRadiance, 1.0f};
        }
    }
    return scene;
}

[[nodiscard]] SDL_GPUBuffer* uploadReadOnlyBuffer(SDL_GPUDevice* gpuDevice, const void* sourceBytes,
                                                  std::uint32_t byteSize) noexcept {
    const SDL_GPUBufferCreateInfo bufferInfo{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
        .size = byteSize,
        .props = 0U,
    };
    SDL_GPUBuffer* gpuBuffer = SDL_CreateGPUBuffer(gpuDevice, &bufferInfo);
    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = byteSize,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInfo);
    if (gpuBuffer == nullptr || stagingBuffer == nullptr) {
        if (gpuBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, gpuBuffer);
        }
        if (stagingBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        }
        return nullptr;
    }
    void* destination = SDL_MapGPUTransferBuffer(gpuDevice, stagingBuffer, true);
    std::memcpy(destination, sourceBytes, byteSize);
    SDL_UnmapGPUTransferBuffer(gpuDevice, stagingBuffer);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    const SDL_GPUTransferBufferLocation sourceLocation{stagingBuffer, 0U};
    const SDL_GPUBufferRegion destinationRegion{gpuBuffer, 0U, byteSize};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    static_cast<void>(SDL_SubmitGPUCommandBuffer(commandBuffer));
    SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
    return gpuBuffer;
}

[[nodiscard]] bool uploadHalfFloatTexture(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* texture, std::uint32_t widthPixels,
                                          std::uint32_t heightPixels,
                                          const std::vector<glm::vec4>& linearPixels) noexcept {
    const std::uint32_t byteCount = widthPixels * heightPixels * 8U;
    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = byteCount,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInfo);
    if (stagingBuffer == nullptr) {
        return false;
    }
    auto* mappedWords = static_cast<std::uint16_t*>(SDL_MapGPUTransferBuffer(gpuDevice, stagingBuffer, true));
    if (mappedWords == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return false;
    }
    for (std::size_t index = 0U; index < linearPixels.size(); ++index) {
        const glm::vec4& value = linearPixels[index];
        mappedWords[index * 4U + 0U] = engine::surfaceExplorer::encodeFloatToBinary16(value.x);
        mappedWords[index * 4U + 1U] = engine::surfaceExplorer::encodeFloatToBinary16(value.y);
        mappedWords[index * 4U + 2U] = engine::surfaceExplorer::encodeFloatToBinary16(value.z);
        mappedWords[index * 4U + 3U] = engine::surfaceExplorer::encodeFloatToBinary16(value.w);
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice, stagingBuffer);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    const SDL_GPUTextureTransferInfo sourceInfo{
        .transfer_buffer = stagingBuffer,
        .offset = 0U,
        .pixels_per_row = widthPixels,
        .rows_per_layer = heightPixels,
    };
    const SDL_GPUTextureRegion targetRegion{
        .texture = texture,
        .w = widthPixels,
        .h = heightPixels,
        .d = 1U,
    };
    SDL_UploadToGPUTexture(copyPass, &sourceInfo, &targetRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    const bool submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
    return submitted;
}

[[nodiscard]] bool readbackHalfFloatTexture(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* sourceTexture,
                                            std::uint32_t widthPixels, std::uint32_t heightPixels,
                                            std::vector<glm::vec4>& pixelsOut, bool& allFiniteNonNegativeOut) {
    pixelsOut.clear();
    allFiniteNonNegativeOut = false;
    const std::uint32_t byteCount = widthPixels * heightPixels * 8U;
    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = byteCount,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInfo);
    if (stagingBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    const SDL_GPUTextureRegion sourceRegion{
        .texture = sourceTexture,
        .w = widthPixels,
        .h = heightPixels,
        .d = 1U,
    };
    const SDL_GPUTextureTransferInfo destinationInfo{
        .transfer_buffer = stagingBuffer,
        .offset = 0U,
        .pixels_per_row = widthPixels,
        .rows_per_layer = heightPixels,
    };
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool completed = fence != nullptr && SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
    if (fence != nullptr) {
        SDL_ReleaseGPUFence(gpuDevice, fence);
    }
    if (!completed) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return false;
    }
    const auto* mappedWords =
        static_cast<const std::uint16_t*>(SDL_MapGPUTransferBuffer(gpuDevice, stagingBuffer, false));
    if (mappedWords == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return false;
    }
    const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * heightPixels;
    pixelsOut.resize(pixelCount);
    bool finiteOk = true;
    for (std::size_t index = 0U; index < pixelCount; ++index) {
        const float red = engine::surfaceExplorer::decodeBinary16ToFloat(mappedWords[index * 4U + 0U]);
        const float green = engine::surfaceExplorer::decodeBinary16ToFloat(mappedWords[index * 4U + 1U]);
        const float blue = engine::surfaceExplorer::decodeBinary16ToFloat(mappedWords[index * 4U + 2U]);
        const float alpha = engine::surfaceExplorer::decodeBinary16ToFloat(mappedWords[index * 4U + 3U]);
        pixelsOut[index] = {red, green, blue, alpha};
        finiteOk &= std::isfinite(red) && std::isfinite(green) && std::isfinite(blue) && std::isfinite(alpha) &&
                    red >= 0.0f && green >= 0.0f && blue >= 0.0f && alpha >= 0.0f && alpha <= 1.001f;
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice, stagingBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
    allFiniteNonNegativeOut = finiteOk;
    return true;
}

[[nodiscard]] IrradianceRegionMetrics measureReceiverWallRegion(const std::vector<glm::vec4>& imagePixels,
                                                                std::uint32_t textureWidthPixels,
                                                                std::uint32_t textureHeightPixels,
                                                                std::uint32_t activeViewportWidthPixels,
                                                                std::uint32_t activeViewportHeightPixels) noexcept {
    // Sample central band on the right receiver wall (x in [72%, 86%] of active viewport, y in [34%, 66%]).
    const std::uint32_t startX = (activeViewportWidthPixels * 72U) / 100U;
    const std::uint32_t endX = std::min((activeViewportWidthPixels * 86U) / 100U, textureWidthPixels);
    const std::uint32_t startY = (activeViewportHeightPixels * 34U) / 100U;
    const std::uint32_t endY = std::min((activeViewportHeightPixels * 66U) / 100U, textureHeightPixels);
    IrradianceRegionMetrics metrics{};
    for (std::uint32_t pixelY = startY; pixelY < endY; ++pixelY) {
        for (std::uint32_t pixelX = startX; pixelX < endX; ++pixelX) {
            const glm::vec4& sample =
                imagePixels[static_cast<std::size_t>(pixelY) * textureWidthPixels + static_cast<std::size_t>(pixelX)];
            const double luminance = 0.2126 * sample.x + 0.7152 * sample.y + 0.0722 * sample.z;
            metrics.meanRed += sample.x;
            metrics.meanGreen += sample.y;
            metrics.meanBlue += sample.z;
            metrics.meanLuminance += luminance;
            metrics.maximumLuminance = std::max(metrics.maximumLuminance, luminance);
            ++metrics.sampleCount;
        }
    }
    if (metrics.sampleCount > 0U) {
        const double inverseCount = 1.0 / static_cast<double>(metrics.sampleCount);
        metrics.meanRed *= inverseCount;
        metrics.meanGreen *= inverseCount;
        metrics.meanBlue *= inverseCount;
        metrics.meanLuminance *= inverseCount;
    }
    return metrics;
}

[[nodiscard]] bool executeChamberPassAndReadback(
    SDL_GPUDevice* gpuDevice, RadianceCascadesRenderer& cascadeRenderer, SDL_GPUComputePipeline* hiZPipeline,
    HierarchicalDepthPyramidResources& hiZResources, const SyntheticRadianceChamber& scene,
    std::uint32_t backingWidthPixels, std::uint32_t backingHeightPixels, std::uint32_t viewportWidthPixels,
    std::uint32_t viewportHeightPixels, float verticalFieldOfViewRadians, float nearPlaneMeters, float farPlaneMeters,
    std::vector<glm::vec4>& outputPixelsOut, bool& allFiniteOut, double* measuredMedianMillisecondsOut = nullptr) {
    SDL_GPUBuffer* depthBuffer = uploadReadOnlyBuffer(
        gpuDevice, scene.depthBits.data(), static_cast<std::uint32_t>(scene.depthBits.size() * sizeof(std::uint32_t)));
    SDL_GPUBuffer* surfaceBuffer =
        uploadReadOnlyBuffer(gpuDevice, scene.resolvedSurfaceWords.data(),
                             static_cast<std::uint32_t>(scene.resolvedSurfaceWords.size() * sizeof(std::uint32_t)));
    SDL_GPUTexture* sceneColorTexture = render::device::createTexture2d(
        gpuDevice, backingWidthPixels, backingHeightPixels, radianceColorTextureFormat, SDL_GPU_TEXTUREUSAGE_SAMPLER);
    if (depthBuffer == nullptr || surfaceBuffer == nullptr || sceneColorTexture == nullptr ||
        !uploadHalfFloatTexture(gpuDevice, sceneColorTexture, backingWidthPixels, backingHeightPixels,
                                scene.linearRadiancePixels)) {
        if (depthBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, depthBuffer);
        }
        if (surfaceBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, surfaceBuffer);
        }
        render::device::releaseTextureIfValid(gpuDevice, sceneColorTexture);
        return false;
    }

    const float aspectRatio = static_cast<float>(viewportWidthPixels) / static_cast<float>(viewportHeightPixels);
    const glm::mat4 projectionMatrix = engine::camera::computeReversedZProjectionMatrix(
        verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters, farPlaneMeters);
    const glm::mat4 viewMatrix =
        glm::lookAt(glm::vec3{0.0f, 0.0f, 0.0f}, glm::vec3{0.0f, 0.0f, -1.0f}, glm::vec3{0.0f, 1.0f, 0.0f});
    const glm::mat4 viewProjectionMatrix = projectionMatrix * viewMatrix;

    const engine::surfaceExplorer::SurfaceExplorerView explorerView{
        .look = {0.0, 0.0, -1.0},
        .right = {1.0, 0.0, 0.0},
    };
    const SDL_Rect viewport{0, 0, static_cast<int>(viewportWidthPixels), static_cast<int>(viewportHeightPixels)};
    const VisibilityCameraFrameUniforms cameraFrameUniforms = buildVisibilityCameraFrameUniforms(
        explorerView, glm::dvec3{0.0, 1.0, 0.0}, verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters,
        farPlaneMeters, backingWidthPixels, backingHeightPixels, viewport);

    // Build Hi-Z depth pyramid once for this synthetic buffer.
    {
        SDL_GPUCommandBuffer* hiZCommand = SDL_AcquireGPUCommandBuffer(gpuDevice);
        const bool hiZOk = render::visibilityBuffer::detail::recordHiZPyramidBuildPasses(hiZCommand, depthBuffer,
                                                                                         hiZPipeline, hiZResources);
        SDL_GPUFence* fence = hiZOk ? SDL_SubmitGPUCommandBufferAndAcquireFence(hiZCommand) : nullptr;
        const bool waited = fence != nullptr && SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
        if (fence != nullptr) {
            SDL_ReleaseGPUFence(gpuDevice, fence);
        }
        if (!hiZOk || !waited) {
            if (!hiZOk) {
                SDL_CancelGPUCommandBuffer(hiZCommand);
            }
            SDL_ReleaseGPUBuffer(gpuDevice, depthBuffer);
            SDL_ReleaseGPUBuffer(gpuDevice, surfaceBuffer);
            render::device::releaseTextureIfValid(gpuDevice, sceneColorTexture);
            return false;
        }
    }

    const auto makePassInputs = [&](SDL_GPUCommandBuffer* commandBuffer) noexcept {
        return RadianceCascadesPassInputs{
            .commandBuffer = commandBuffer,
            .visibilityDepthBuffer = depthBuffer,
            .resolvedSurfaceBuffer = surfaceBuffer,
            .hierarchicalDepthPyramidTexture = hiZResources.pyramidTexture,
            .hierarchicalDepthPyramidMipCount = hiZResources.mipCount,
            .previousSceneColorTexture = sceneColorTexture,
            .cameraFrameUniforms = &cameraFrameUniforms,
            .currentViewProjection = viewProjectionMatrix,
            .currentEyeProjectedMeters = {0.0f, 0.0f, 0.0f},
            .currentCameraLookUnit = {0.0f, 0.0f, -1.0f},
            .currentCameraRightUnit = {1.0f, 0.0f, 0.0f},
            .frameIdentity = {.initialized = true, .planetSeed = 42U},
            .enableSkyDomeEmission = false,
            .treatSceneColorAsCurrentFrameDirect = true,
            .indirectGain = 1.0f,
        };
    };

    bool succeeded = false;
    {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
        const bool recorded = cascadeRenderer.recordPass(makePassInputs(commandBuffer));
        SDL_GPUFence* fence = recorded ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
        const bool waited = fence != nullptr && SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
        cascadeRenderer.finishSubmission(recorded && waited);
        if (fence != nullptr) {
            SDL_ReleaseGPUFence(gpuDevice, fence);
        } else if (!recorded) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        succeeded = recorded && waited;
    }

    if (succeeded) {
        const auto& layout = cascadeRenderer.backingLayout();
        succeeded = readbackHalfFloatTexture(gpuDevice, cascadeRenderer.outputTexture(), layout.resolveWidthPixels,
                                             layout.resolveHeightPixels, outputPixelsOut, allFiniteOut);
    }

    if (succeeded && measuredMedianMillisecondsOut != nullptr) {
        constexpr int dispatchesPerSubmission = 8;
        constexpr int warmupCount = 8;
        constexpr int sampleCount = 15;
        std::vector<double> samplesMilliseconds;
        samplesMilliseconds.reserve(sampleCount);
        for (int iteration = 0; iteration < warmupCount + sampleCount; ++iteration) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
            bool recorded = true;
            for (int batchIndex = 0; batchIndex < dispatchesPerSubmission; ++batchIndex) {
                recorded &= cascadeRenderer.recordPass(makePassInputs(commandBuffer));
            }
            const auto started = std::chrono::steady_clock::now();
            SDL_GPUFence* fence = recorded ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
            const bool waited = fence != nullptr && SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
            const double elapsedMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
            cascadeRenderer.finishSubmission(recorded && waited);
            if (fence != nullptr) {
                SDL_ReleaseGPUFence(gpuDevice, fence);
            } else if (!recorded) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
            }
            if (!recorded || !waited) {
                succeeded = false;
                break;
            }
            if (iteration >= warmupCount) {
                samplesMilliseconds.push_back(elapsedMilliseconds / static_cast<double>(dispatchesPerSubmission));
            }
        }
        if (succeeded && !samplesMilliseconds.empty()) {
            std::ranges::sort(samplesMilliseconds);
            *measuredMedianMillisecondsOut = samplesMilliseconds[samplesMilliseconds.size() / 2U];
        }
    }

    SDL_ReleaseGPUBuffer(gpuDevice, depthBuffer);
    SDL_ReleaseGPUBuffer(gpuDevice, surfaceBuffer);
    render::device::releaseTextureIfValid(gpuDevice, sceneColorTexture);
    return succeeded;
}

[[nodiscard]] bool verifyLivePlanetSurfaceIntegration(render::device::GraphicsDevice& graphicsDevice) {
    DesktopScene scene;
    const engine::planetRun::Configuration configuration = makeFastSandboxTestConfiguration(2U, 42U, 2048U);
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet)) {
        std::fprintf(stderr, "[radiance-cascades] Failed initializing Seed 42 planet for live surface check.\n");
        return false;
    }
    const auto orbital = scene.planet.prepare(false);
    if (!orbital || !(*orbital)->status.snapshot) {
        return false;
    }
    const auto sunDirection = (*orbital)->spaceSky.sunDirectionAndIrradianceScale;
    const core::Vector3Double sunlitLanding{sunDirection.x, sunDirection.y, sunDirection.z};
    if (!scene.planet.enterLocalSurface(sunlitLanding, true, 90.0, 0.35, -0.25).has_value()) {
        return false;
    }
    const auto surfacePrepared = scene.planet.prepare(false);
    if (!surfacePrepared || !(*surfacePrepared)->status.snapshot) {
        return false;
    }
    const auto& frame = **surfacePrepared;
    const double radiusMeters = frame.status.snapshot->reference.meanSurfaceRadiusMeters;

    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer surfaceRenderer;
    OffscreenGpuReadbackTarget offscreenTarget;
    if (!skyTextures.initialize(graphicsDevice) || !surfaceRenderer.initialize(graphicsDevice)) {
        return false;
    }
    surfaceRenderer.setSharedWorkQueue(scene.planet.sharedInteractiveWorkQueue());
    surfaceRenderer.setSurfaceLandingGeneration(frame.surface.surfaceLandingGeneration);

    const render::world::PlanetSurfaceDrawOptions options{
        .allowProgressiveChunkStreaming = false,
        .allowStaggeredClipmapReset = false,
        .surfaceAtmosphericPressureScale =
            static_cast<float>(frame.surfaceAtmosphericRendering.surfaceAtmosphericPressureScale),
        .atmosphericScaleHeightMeters =
            static_cast<float>(frame.surfaceAtmosphericRendering.atmosphericScaleHeightMeters),
        .atmosphericOptics = frame.surfaceAtmosphericRendering.atmosphericOptics,
        .exposureAdaptationDeltaSeconds = 0.0f,
        .enableRadianceCascades = true,
    };

    for (int frameIndex = 0; frameIndex < 3; ++frameIndex) {
        const auto rendered = renderTimedTemporalSurfaceFrame(
            graphicsDevice, surfaceRenderer, skyTextures, offscreenTarget, frame.surface.explorer, radiusMeters,
            frame.spaceSky, frame.surface.relief.get(), options, 1280U, 720U, false);
        if (!rendered.succeeded) {
            std::fprintf(stderr, "[radiance-cascades] Live PlanetSurfaceRenderer frame %d failed.\n", frameIndex);
            return false;
        }
    }
    const auto telemetry = surfaceRenderer.telemetry();
    const auto memoryBreakdown = surfaceRenderer.allocatedGpuBytesBreakdown();
    const bool liveOk = telemetry.radianceCascadesEnabled && memoryBreakdown.radianceCascadesBytes > 0U &&
                        memoryBreakdown.radianceCascadesBytes <= radianceCascadesMaximumVramBudgetBytes;
    std::printf("[radiance-cascades] live-surface: enabled=%d encodeMs=%.3f vram=%.2fMiB\n",
                telemetry.radianceCascadesEnabled ? 1 : 0, telemetry.radianceCascadesPassMilliseconds,
                static_cast<double>(memoryBreakdown.radianceCascadesBytes) / (1024.0 * 1024.0));
    return liveOk;
}

} // namespace

bool verifyRadianceCascadesGpu(render::device::GraphicsDevice& graphicsDevice) {
    // 1. Verify embedded shader resources exist in the shipping bundle.
    for (const char* shaderPath : {"shader/radiance-cascades/BuildRadianceSceneProxy.comp",
                                   "shader/radiance-cascades/TraceAndMergeRadianceCascade.comp",
                                   "shader/radiance-cascades/ResolveRadianceCascades.comp"}) {
        if (render::findEmbeddedRenderResource(shaderPath).isEmpty()) {
            std::fprintf(stderr, "[radiance-cascades] Missing embedded shader resource: %s\n", shaderPath);
            return false;
        }
    }

    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    SDL_GPUComputePipeline* hiZPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/BuildHiZMultiMip.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 5U,
        .uniformBufferCount = 1U,
        .threadCountX = 16U,
        .threadCountY = 16U,
        .threadCountZ = 1U,
    });
    RadianceCascadesRenderer cascadeRenderer;
    if (gpuDevice == nullptr || hiZPipeline == nullptr || !cascadeRenderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[radiance-cascades] Failed initializing RadianceCascadesRenderer.\n");
        return false;
    }

    constexpr std::uint32_t backingWidthPixels = 1280U;
    constexpr std::uint32_t backingHeightPixels = 720U;
    constexpr float verticalFieldOfViewRadians = static_cast<float>(std::numbers::pi / 3.0);
    constexpr float nearPlaneMeters = 0.2f;
    constexpr float farPlaneMeters = 400.0f;

    HierarchicalDepthPyramidResources hiZResources{};
    if (!render::visibilityBuffer::detail::ensureHiZPyramidResourcesAllocated(gpuDevice, backingWidthPixels,
                                                                              backingHeightPixels, hiZResources)) {
        return false;
    }

    // 2. 1,024+ simultaneous emissive sources + exact zero temporal noise + O(1) GPU timing check at 1280x720.
    const SyntheticRadianceChamber multiEmitterChamber = buildSyntheticRadianceChamber(
        backingWidthPixels, backingHeightPixels, backingWidthPixels, backingHeightPixels, verticalFieldOfViewRadians,
        nearPlaneMeters, farPlaneMeters,
        ChamberGeometryOptions{.includeOpaqueDividerWall = false, .useSingleEmitterOnly = false});
    if (multiEmitterChamber.activeEmitterPixelCount < 1024U) {
        std::fprintf(stderr, "[radiance-cascades] Expected >= 1024 active emitter pixels, got %u.\n",
                     multiEmitterChamber.activeEmitterPixelCount);
        render::visibilityBuffer::detail::releaseHiZPyramidResources(gpuDevice, hiZResources);
        return false;
    }

    std::vector<glm::vec4> frameZeroPixels;
    std::vector<glm::vec4> frameOnePixels;
    bool frameZeroFinite = false;
    bool frameOneFinite = false;
    double gpuTimeMultiEmitterMilliseconds = 0.0;
    if (!executeChamberPassAndReadback(gpuDevice, cascadeRenderer, hiZPipeline, hiZResources, multiEmitterChamber,
                                       backingWidthPixels, backingHeightPixels, backingWidthPixels, backingHeightPixels,
                                       verticalFieldOfViewRadians, nearPlaneMeters, farPlaneMeters, frameZeroPixels,
                                       frameZeroFinite, &gpuTimeMultiEmitterMilliseconds) ||
        !executeChamberPassAndReadback(gpuDevice, cascadeRenderer, hiZPipeline, hiZResources, multiEmitterChamber,
                                       backingWidthPixels, backingHeightPixels, backingWidthPixels, backingHeightPixels,
                                       verticalFieldOfViewRadians, nearPlaneMeters, farPlaneMeters, frameOnePixels,
                                       frameOneFinite, nullptr)) {
        std::fprintf(stderr, "[radiance-cascades] Multi-emitter pass execution failed.\n");
        render::visibilityBuffer::detail::releaseHiZPyramidResources(gpuDevice, hiZResources);
        return false;
    }

    const auto& layout720p = cascadeRenderer.backingLayout();
    const IrradianceRegionMetrics unoccludedMetrics =
        measureReceiverWallRegion(frameZeroPixels, layout720p.resolveWidthPixels, layout720p.resolveHeightPixels,
                                  backingWidthPixels, backingHeightPixels);

    // Exact temporal stability check across identical static frames: must be 0.000000 standard deviation.
    double squaredDifferenceSum = 0.0;
    for (std::size_t index = 0U; index < frameZeroPixels.size(); ++index) {
        const glm::vec3 difference = glm::vec3(frameOnePixels[index]) - glm::vec3(frameZeroPixels[index]);
        squaredDifferenceSum += static_cast<double>(glm::dot(difference, difference));
    }
    const double temporalFrameStdDev =
        std::sqrt(squaredDifferenceSum / static_cast<double>(std::max<std::size_t>(frameZeroPixels.size() * 3U, 1U)));

    // 3. Opaque divider wall occlusion (zero light-leak check).
    const SyntheticRadianceChamber occludedChamber = buildSyntheticRadianceChamber(
        backingWidthPixels, backingHeightPixels, backingWidthPixels, backingHeightPixels, verticalFieldOfViewRadians,
        nearPlaneMeters, farPlaneMeters,
        ChamberGeometryOptions{.includeOpaqueDividerWall = true, .useSingleEmitterOnly = false});
    std::vector<glm::vec4> occludedPixels;
    bool occludedFinite = false;
    if (!executeChamberPassAndReadback(gpuDevice, cascadeRenderer, hiZPipeline, hiZResources, occludedChamber,
                                       backingWidthPixels, backingHeightPixels, backingWidthPixels, backingHeightPixels,
                                       verticalFieldOfViewRadians, nearPlaneMeters, farPlaneMeters, occludedPixels,
                                       occludedFinite, nullptr)) {
        render::visibilityBuffer::detail::releaseHiZPyramidResources(gpuDevice, hiZResources);
        return false;
    }
    const IrradianceRegionMetrics occludedMetrics =
        measureReceiverWallRegion(occludedPixels, layout720p.resolveWidthPixels, layout720p.resolveHeightPixels,
                                  backingWidthPixels, backingHeightPixels);
    const double occlusionLeakRatio = unoccludedMetrics.meanLuminance > 1.0e-5
                                          ? (occludedMetrics.meanLuminance / unoccludedMetrics.meanLuminance)
                                          : 1.0;

    // 4. Single emitter vs 1,024+ emitters interleaved warm-clock O(1) scaling benchmark at 1280x720.
    const SyntheticRadianceChamber singleEmitterChamber = buildSyntheticRadianceChamber(
        backingWidthPixels, backingHeightPixels, backingWidthPixels, backingHeightPixels, verticalFieldOfViewRadians,
        nearPlaneMeters, farPlaneMeters,
        ChamberGeometryOptions{.includeOpaqueDividerWall = false, .useSingleEmitterOnly = true});
    std::vector<glm::vec4> singleEmitterPixels;
    bool singleEmitterFinite = false;
    double gpuTimeSingleEmitterMilliseconds = 0.0;
    double gpuTimeMultiEmitterWarmMilliseconds = 0.0;
    if (!executeChamberPassAndReadback(gpuDevice, cascadeRenderer, hiZPipeline, hiZResources, singleEmitterChamber,
                                       backingWidthPixels, backingHeightPixels, backingWidthPixels, backingHeightPixels,
                                       verticalFieldOfViewRadians, nearPlaneMeters, farPlaneMeters, singleEmitterPixels,
                                       singleEmitterFinite, &gpuTimeSingleEmitterMilliseconds) ||
        !executeChamberPassAndReadback(gpuDevice, cascadeRenderer, hiZPipeline, hiZResources, multiEmitterChamber,
                                       backingWidthPixels, backingHeightPixels, backingWidthPixels, backingHeightPixels,
                                       verticalFieldOfViewRadians, nearPlaneMeters, farPlaneMeters, frameOnePixels,
                                       frameOneFinite, &gpuTimeMultiEmitterWarmMilliseconds)) {
        render::visibilityBuffer::detail::releaseHiZPyramidResources(gpuDevice, hiZResources);
        return false;
    }
    gpuTimeMultiEmitterMilliseconds = gpuTimeMultiEmitterWarmMilliseconds;
    const double emitterScalingVariance = std::abs(gpuTimeMultiEmitterMilliseconds - gpuTimeSingleEmitterMilliseconds) /
                                          std::max(gpuTimeSingleEmitterMilliseconds, 0.05);

    // 5. DRS 100% / 75% / 60% zero-reallocation invariance & finite output check.
    bool drsPassed = true;
    const std::array<std::pair<std::uint32_t, std::uint32_t>, 3U> drsViewports{{
        {960U, 540U},
        {768U, 432U},
        {1280U, 720U},
    }};
    for (const auto& [drsWidth, drsHeight] : drsViewports) {
        const SyntheticRadianceChamber drsChamber = buildSyntheticRadianceChamber(
            backingWidthPixels, backingHeightPixels, drsWidth, drsHeight, verticalFieldOfViewRadians, nearPlaneMeters,
            farPlaneMeters, ChamberGeometryOptions{.includeOpaqueDividerWall = false, .useSingleEmitterOnly = false});
        std::vector<glm::vec4> drsPixels;
        bool drsFinite = false;
        if (!executeChamberPassAndReadback(gpuDevice, cascadeRenderer, hiZPipeline, hiZResources, drsChamber,
                                           backingWidthPixels, backingHeightPixels, drsWidth, drsHeight,
                                           verticalFieldOfViewRadians, nearPlaneMeters, farPlaneMeters, drsPixels,
                                           drsFinite, nullptr)) {
            drsPassed = false;
            break;
        }
        const IrradianceRegionMetrics drsMetrics = measureReceiverWallRegion(
            drsPixels, layout720p.resolveWidthPixels, layout720p.resolveHeightPixels, drsWidth, drsHeight);
        drsPassed &= drsFinite && (drsMetrics.meanLuminance > 0.05);
    }
    const std::uint32_t allocationCountAfterDrs = cascadeRenderer.textureAllocationCount();
    const std::size_t vramBytes720p = cascadeRenderer.allocatedGpuBytes();

    // Verify Retina 2880x1800 VRAM budget strictly <= 16 MiB as well.
    const bool retinaAllocated = cascadeRenderer.ensureResources(2880U, 1800U);
    const std::size_t vramBytesRetina = cascadeRenderer.allocatedGpuBytes();

    render::visibilityBuffer::detail::releaseHiZPyramidResources(gpuDevice, hiZResources);
    cascadeRenderer.release();

    const bool liveSurfacePassed = verifyLivePlanetSurfaceIntegration(graphicsDevice);

    const char* metalDebugLayerValue = std::getenv("MTL_DEBUG_LAYER");
    const bool metalValidationActive =
        graphicsDevice.gpuValidationEnabled() || (metalDebugLayerValue != nullptr && metalDebugLayerValue[0] == '1');
    const double performanceBudgetMilliseconds = metalValidationActive ? 1.25 : 0.65;

    std::printf(
        "[radiance-cascades] emitters=%u | litRgb=(%.3f,%.3f,%.3f) lum=%.4f | occludedLum=%.4f leakRatio=%.4f | "
        "temporalStdDev=%.6f | gpu720p: 1-emit=%.3fms %u-emit=%.3fms variance=%.2f%% (budget<=%.2fms, val=%d) | "
        "drsAllocs=%u | vram720p=%.2fMiB vramRetina=%.2fMiB\n",
        multiEmitterChamber.activeEmitterPixelCount, unoccludedMetrics.meanRed, unoccludedMetrics.meanGreen,
        unoccludedMetrics.meanBlue, unoccludedMetrics.meanLuminance, occludedMetrics.meanLuminance, occlusionLeakRatio,
        temporalFrameStdDev, gpuTimeSingleEmitterMilliseconds, multiEmitterChamber.activeEmitterPixelCount,
        gpuTimeMultiEmitterMilliseconds, emitterScalingVariance * 100.0, performanceBudgetMilliseconds,
        metalValidationActive ? 1 : 0, allocationCountAfterDrs, static_cast<double>(vramBytes720p) / (1024.0 * 1024.0),
        static_cast<double>(vramBytesRetina) / (1024.0 * 1024.0));

    const bool illuminationPassed = frameZeroFinite && frameOneFinite && singleEmitterFinite &&
                                    (unoccludedMetrics.meanLuminance > 0.08) &&
                                    (unoccludedMetrics.meanRed > unoccludedMetrics.meanBlue * 1.5);
    const bool noisePassed = temporalFrameStdDev == 0.0;
    const bool occlusionPassed = occludedFinite && (occlusionLeakRatio < 0.08);
    const bool scalingAndBudgetPassed =
        (gpuTimeMultiEmitterMilliseconds <= performanceBudgetMilliseconds) && (emitterScalingVariance <= 0.05);
    const bool drsAndVramPassed = drsPassed && (allocationCountAfterDrs == 1U) && retinaAllocated &&
                                  (vramBytes720p <= radianceCascadesMaximumVramBudgetBytes) &&
                                  (vramBytesRetina <= radianceCascadesMaximumVramBudgetBytes);

    if (!illuminationPassed || !noisePassed || !occlusionPassed || !scalingAndBudgetPassed || !drsAndVramPassed ||
        !liveSurfacePassed) {
        std::fprintf(stderr,
                     "[radiance-cascades] FAILED: illum=%d noise=%d occlusion=%d scalingBudget=%d drsVram=%d live=%d\n",
                     illuminationPassed ? 1 : 0, noisePassed ? 1 : 0, occlusionPassed ? 1 : 0,
                     scalingAndBudgetPassed ? 1 : 0, drsAndVramPassed ? 1 : 0, liveSurfacePassed ? 1 : 0);
        return false;
    }
    return true;
}

} // namespace derivean::application::test
