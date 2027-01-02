// Cohesion note (844 lines): headless GPU contract verification suite for Issue #810 covering embedded shader
// registration, EGSR 2023 thin-occluder zero-halo bitmask AO, concave crevice occlusion, reprojected 1-bounce colored
// micro-bounce + camera-cut reset, DRS 75%/60% zero-reallocation invariance, and 1280x720 GPU pass timing (< 0.45 ms).
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "resource/fn/EmbeddedResources.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "visibility-bitmask-occlusion/service/VisibilityBitmaskOcclusionRenderer.hpp"
#include "visibility-buffer/fn/AcquireVisibilityBufferPipelines.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"
#include "visibility-buffer/fn/HierarchicalDepthPyramidHelpers.hpp"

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

using namespace render::visibilityBitmaskOcclusion;
using namespace render::visibilityBuffer;

struct SyntheticVisibilityScene {
    std::vector<std::uint32_t> depthBits;
    std::vector<std::uint32_t> resolvedSurfaceWords;
    std::vector<glm::vec4> linearRadiancePixels;
};

struct OcclusionBounceStats {
    double meanOcclusion = 0.0;
    double meanRedBounce = 0.0;
    double meanGreenBounce = 0.0;
    double meanBlueBounce = 0.0;
};

[[nodiscard]] std::uint32_t packOctahedralNormalSnorm16(const glm::vec3& unitNormal) noexcept {
    const float componentSum = std::abs(unitNormal.x) + std::abs(unitNormal.y) + std::abs(unitNormal.z);
    const glm::vec3 projected = componentSum > 1.0e-7f ? (unitNormal / componentSum) : glm::vec3{0.0f, 1.0f, 0.0f};
    glm::vec2 octahedral{projected.x, projected.z};
    if (projected.y < 0.0f) {
        octahedral = (glm::vec2{1.0f, 1.0f} - glm::vec2{std::abs(octahedral.y), std::abs(octahedral.x)}) *
                     glm::vec2{octahedral.x >= 0.0f ? 1.0f : -1.0f, octahedral.y >= 0.0f ? 1.0f : -1.0f};
    }
    const auto quantizedX = static_cast<std::int16_t>(std::lround(std::clamp(octahedral.x, -1.0f, 1.0f) * 32767.0f));
    const auto quantizedY = static_cast<std::int16_t>(std::lround(std::clamp(octahedral.y, -1.0f, 1.0f) * 32767.0f));
    return (static_cast<std::uint32_t>(static_cast<std::uint16_t>(quantizedX)) & 0xFFFFU) |
           ((static_cast<std::uint32_t>(static_cast<std::uint16_t>(quantizedY)) & 0xFFFFU) << 16U);
}

[[nodiscard]] float encodeReversedZDepth(float linearDepthMeters, float nearPlaneMeters,
                                         float farPlaneMeters) noexcept {
    const float deviceDepth = (nearPlaneMeters * (farPlaneMeters - linearDepthMeters)) /
                              (linearDepthMeters * (farPlaneMeters - nearPlaneMeters));
    return std::clamp(deviceDepth, 0.0f, 1.0f);
}

[[nodiscard]] SDL_GPUBuffer* createUploadedStorageBuffer(SDL_GPUDevice* gpuDevice, const void* payload,
                                                         std::uint32_t byteSize) noexcept {
    const SDL_GPUBufferCreateInfo bufferDescription{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
        .size = byteSize,
        .props = 0U,
    };
    SDL_GPUBuffer* storageBuffer = SDL_CreateGPUBuffer(gpuDevice, &bufferDescription);
    const SDL_GPUTransferBufferCreateInfo transferDescription{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = byteSize,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferDescription);
    if (storageBuffer == nullptr || transferBuffer == nullptr) {
        if (storageBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, storageBuffer);
        }
        if (transferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
        }
        return nullptr;
    }
    void* mapped = SDL_MapGPUTransferBuffer(gpuDevice, transferBuffer, true);
    std::memcpy(mapped, payload, byteSize);
    SDL_UnmapGPUTransferBuffer(gpuDevice, transferBuffer);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    const SDL_GPUTransferBufferLocation sourceLocation{transferBuffer, 0U};
    const SDL_GPUBufferRegion destinationRegion{storageBuffer, 0U, byteSize};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    static_cast<void>(SDL_SubmitGPUCommandBuffer(commandBuffer));
    SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    return storageBuffer;
}

[[nodiscard]] bool uploadRgba16FloatTexture(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* destinationTexture,
                                            std::uint32_t widthPixels, std::uint32_t heightPixels,
                                            const std::vector<glm::vec4>& linearPixels) noexcept {
    const std::uint32_t byteSize = widthPixels * heightPixels * 8U;
    const SDL_GPUTransferBufferCreateInfo transferDescription{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = byteSize,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferDescription);
    if (transferBuffer == nullptr) {
        return false;
    }
    auto* mappedHalfWords = static_cast<std::uint16_t*>(SDL_MapGPUTransferBuffer(gpuDevice, transferBuffer, true));
    if (mappedHalfWords == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
        return false;
    }
    for (std::size_t pixelIndex = 0U; pixelIndex < linearPixels.size(); ++pixelIndex) {
        const glm::vec4& color = linearPixels[pixelIndex];
        mappedHalfWords[pixelIndex * 4U + 0U] = engine::surfaceExplorer::encodeFloatToBinary16(color.x);
        mappedHalfWords[pixelIndex * 4U + 1U] = engine::surfaceExplorer::encodeFloatToBinary16(color.y);
        mappedHalfWords[pixelIndex * 4U + 2U] = engine::surfaceExplorer::encodeFloatToBinary16(color.z);
        mappedHalfWords[pixelIndex * 4U + 3U] = engine::surfaceExplorer::encodeFloatToBinary16(color.w);
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice, transferBuffer);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    const SDL_GPUTextureTransferInfo sourceTransfer{
        .transfer_buffer = transferBuffer,
        .offset = 0U,
        .pixels_per_row = widthPixels,
        .rows_per_layer = heightPixels,
    };
    const SDL_GPUTextureRegion destinationRegion{
        .texture = destinationTexture,
        .w = widthPixels,
        .h = heightPixels,
        .d = 1U,
    };
    SDL_UploadToGPUTexture(copyPass, &sourceTransfer, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    const bool submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    return submitted;
}

[[nodiscard]] bool downloadRgba16FloatTexture(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* sourceTexture,
                                              std::uint32_t widthPixels, std::uint32_t heightPixels,
                                              std::vector<glm::vec4>& pixelsOut, bool& allFiniteOut) {
    pixelsOut.clear();
    allFiniteOut = false;
    const std::uint32_t byteSize = widthPixels * heightPixels * 8U;
    const SDL_GPUTransferBufferCreateInfo transferDescription{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = byteSize,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* downloadBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferDescription);
    if (downloadBuffer == nullptr) {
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
    const SDL_GPUTextureTransferInfo destinationTransfer{
        .transfer_buffer = downloadBuffer,
        .offset = 0U,
        .pixels_per_row = widthPixels,
        .rows_per_layer = heightPixels,
    };
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationTransfer);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    bool completed = false;
    if (fence != nullptr) {
        completed = SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
        SDL_ReleaseGPUFence(gpuDevice, fence);
    }
    if (!completed) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, downloadBuffer);
        return false;
    }
    const auto* mappedHalfWords =
        static_cast<const std::uint16_t*>(SDL_MapGPUTransferBuffer(gpuDevice, downloadBuffer, false));
    if (mappedHalfWords == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, downloadBuffer);
        return false;
    }
    const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * heightPixels;
    pixelsOut.resize(pixelCount);
    bool finite = true;
    for (std::size_t pixelIndex = 0U; pixelIndex < pixelCount; ++pixelIndex) {
        const float red = engine::surfaceExplorer::decodeBinary16ToFloat(mappedHalfWords[pixelIndex * 4U + 0U]);
        const float green = engine::surfaceExplorer::decodeBinary16ToFloat(mappedHalfWords[pixelIndex * 4U + 1U]);
        const float blue = engine::surfaceExplorer::decodeBinary16ToFloat(mappedHalfWords[pixelIndex * 4U + 2U]);
        const float alpha = engine::surfaceExplorer::decodeBinary16ToFloat(mappedHalfWords[pixelIndex * 4U + 3U]);
        pixelsOut[pixelIndex] = {red, green, blue, alpha};
        finite &= std::isfinite(red) && std::isfinite(green) && std::isfinite(blue) && std::isfinite(alpha) &&
                  red >= 0.0f && green >= 0.0f && blue >= 0.0f && alpha >= 0.0f && alpha <= 1.001f;
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice, downloadBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, downloadBuffer);
    allFiniteOut = finite;
    return true;
}

[[nodiscard]] OcclusionBounceStats sampleRegionStats(const std::vector<glm::vec4>& imagePixels,
                                                     std::uint32_t backingWidthPixels,
                                                     std::uint32_t viewportWidthPixels,
                                                     std::uint32_t viewportHeightPixels, const glm::ivec2& centerPixel,
                                                     int radiusPixels) noexcept {
    double occlusionSum = 0.0;
    double redSum = 0.0;
    double greenSum = 0.0;
    double blueSum = 0.0;
    int count = 0;
    for (int offsetY = -radiusPixels; offsetY <= radiusPixels; ++offsetY) {
        for (int offsetX = -radiusPixels; offsetX <= radiusPixels; ++offsetX) {
            const int pixelX = std::clamp(centerPixel.x + offsetX, 0, static_cast<int>(viewportWidthPixels) - 1);
            const int pixelY = std::clamp(centerPixel.y + offsetY, 0, static_cast<int>(viewportHeightPixels) - 1);
            const glm::vec4& sample =
                imagePixels[static_cast<std::size_t>(pixelY) * backingWidthPixels + static_cast<std::size_t>(pixelX)];
            redSum += sample.x;
            greenSum += sample.y;
            blueSum += sample.z;
            occlusionSum += sample.w;
            ++count;
        }
    }
    const double inverseCount = count > 0 ? (1.0 / static_cast<double>(count)) : 0.0;
    return {occlusionSum * inverseCount, redSum * inverseCount, greenSum * inverseCount, blueSum * inverseCount};
}

[[nodiscard]] glm::ivec2 projectWorldPointToViewportPixel(const glm::mat4& viewProjection,
                                                          const glm::vec3& cameraOrigin, const glm::vec3& worldPoint,
                                                          std::uint32_t viewportWidthPixels,
                                                          std::uint32_t viewportHeightPixels) noexcept {
    const glm::vec4 clip = viewProjection * glm::vec4(worldPoint - cameraOrigin, 1.0f);
    const glm::vec2 normalizedDevice = glm::vec2(clip.x, clip.y) / clip.w;
    return {
        static_cast<int>((normalizedDevice.x * 0.5f + 0.5f) * static_cast<float>(viewportWidthPixels)),
        static_cast<int>((0.5f - normalizedDevice.y * 0.5f) * static_cast<float>(viewportHeightPixels)),
    };
}

[[nodiscard]] bool intersectAxisAlignedBox(const glm::vec3& origin, const glm::vec3& direction,
                                           const glm::vec3& boxMinimum, const glm::vec3& boxMaximum, float& hitTimeOut,
                                           glm::vec3& hitNormalOut) noexcept {
    float minimumTime = -1.0e9f;
    float maximumTime = 1.0e9f;
    glm::vec3 entryNormal{0.0f, 1.0f, 0.0f};
    for (int axis = 0; axis < 3; ++axis) {
        if (std::abs(direction[axis]) < 1.0e-6f) {
            if (origin[axis] < boxMinimum[axis] || origin[axis] > boxMaximum[axis]) {
                return false;
            }
            continue;
        }
        const float inverseDirection = 1.0f / direction[axis];
        float timeZero = (boxMinimum[axis] - origin[axis]) * inverseDirection;
        float timeOne = (boxMaximum[axis] - origin[axis]) * inverseDirection;
        glm::vec3 axisNormal{0.0f, 0.0f, 0.0f};
        axisNormal[axis] = -1.0f;
        if (timeZero > timeOne) {
            std::swap(timeZero, timeOne);
            axisNormal[axis] = 1.0f;
        }
        if (timeZero > minimumTime) {
            minimumTime = timeZero;
            entryNormal = axisNormal;
        }
        maximumTime = std::min(maximumTime, timeOne);
        if (minimumTime > maximumTime) {
            return false;
        }
    }
    if (minimumTime <= 0.0f) {
        return false;
    }
    hitTimeOut = minimumTime;
    hitNormalOut = entryNormal;
    return true;
}

[[nodiscard]] SyntheticVisibilityScene buildSyntheticScene(
    const VisibilityCameraFrameUniforms& cameraFrame, const glm::vec3& cameraOrigin, std::uint32_t backingWidthPixels,
    std::uint32_t backingHeightPixels, std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
    float nearPlaneMeters, float farPlaneMeters, bool includeFloatingThinLedge, bool includeConcaveCornerWalls) {
    const std::size_t backingPixelCount = static_cast<std::size_t>(backingWidthPixels) * backingHeightPixels;
    SyntheticVisibilityScene scene{};
    scene.depthBits.assign(backingPixelCount, 0U);
    scene.resolvedSurfaceWords.assign(backingPixelCount * 8U, 0U);
    scene.linearRadiancePixels.assign(backingPixelCount, {0.0f, 0.0f, 0.0f, 1.0f});

    for (std::uint32_t row = 0U; row < viewportHeightPixels; ++row) {
        for (std::uint32_t column = 0U; column < viewportWidthPixels; ++column) {
            const float normalizedDeviceX =
                ((static_cast<float>(column) + 0.5f) / static_cast<float>(viewportWidthPixels)) * 2.0f - 1.0f;
            const float normalizedDeviceY =
                1.0f - ((static_cast<float>(row) + 0.5f) / static_cast<float>(viewportHeightPixels)) * 2.0f;
            const glm::vec3 ray = glm::vec3(cameraFrame.viewLookAndNearPlaneMeters) +
                                  glm::vec3(cameraFrame.viewRightScaledAndFarPlaneMeters) * normalizedDeviceX +
                                  glm::vec3(cameraFrame.viewUpScaledAndReserved) * normalizedDeviceY;

            float bestLinearDepth = farPlaneMeters + 1.0f;
            glm::vec3 bestNormal{0.0f, 1.0f, 0.0f};
            glm::vec3 bestRadiance{0.0f, 0.0f, 0.0f};

            // Horizontal floor plane y = 0.
            if (ray.y < -1.0e-5f) {
                const float floorDepth = -cameraOrigin.y / ray.y;
                if (floorDepth > nearPlaneMeters && floorDepth < bestLinearDepth) {
                    bestLinearDepth = floorDepth;
                    bestNormal = {0.0f, 1.0f, 0.0f};
                    bestRadiance = {0.04f, 0.04f, 0.04f};
                }
            }
            // Thin foreground hovering rock/ledge (2.0+ m closer to camera than background floor behind it).
            if (includeFloatingThinLedge) {
                float ledgeDepth = 0.0f;
                glm::vec3 ledgeNormal{0.0f, 1.0f, 0.0f};
                if (intersectAxisAlignedBox(cameraOrigin, ray, {-0.30f, 0.96f, 1.35f}, {0.30f, 1.18f, 1.60f},
                                            ledgeDepth, ledgeNormal) &&
                    ledgeDepth > nearPlaneMeters && ledgeDepth < bestLinearDepth) {
                    bestLinearDepth = ledgeDepth;
                    bestNormal = ledgeNormal;
                    bestRadiance = {0.35f, 0.35f, 0.35f};
                }
            }
            // Concave 90-degree crevice corner with sunlit terracotta vertical walls rising straight from floor y = 0.
            if (includeConcaveCornerWalls) {
                float rightWallDepth = 0.0f;
                glm::vec3 rightWallNormal{-1.0f, 0.0f, 0.0f};
                if (intersectAxisAlignedBox(cameraOrigin, ray, {0.35f, 0.0f, 0.80f}, {0.95f, 2.60f, 4.20f},
                                            rightWallDepth, rightWallNormal) &&
                    rightWallDepth > nearPlaneMeters && rightWallDepth < bestLinearDepth) {
                    bestLinearDepth = rightWallDepth;
                    bestNormal = rightWallNormal;
                    bestRadiance = {2.60f, 0.58f, 0.14f};
                }
                float backWallDepth = 0.0f;
                glm::vec3 backWallNormal{0.0f, 0.0f, -1.0f};
                if (intersectAxisAlignedBox(cameraOrigin, ray, {-1.20f, 0.0f, 3.20f}, {0.95f, 2.60f, 3.80f},
                                            backWallDepth, backWallNormal) &&
                    backWallDepth > nearPlaneMeters && backWallDepth < bestLinearDepth) {
                    bestLinearDepth = backWallDepth;
                    bestNormal = backWallNormal;
                    bestRadiance = {2.20f, 0.52f, 0.14f};
                }
            }

            if (bestLinearDepth > nearPlaneMeters && bestLinearDepth < farPlaneMeters) {
                const std::size_t pixelIndex = static_cast<std::size_t>(row) * backingWidthPixels + column;
                scene.depthBits[pixelIndex] = std::bit_cast<std::uint32_t>(
                    encodeReversedZDepth(bestLinearDepth, nearPlaneMeters, farPlaneMeters));
                scene.resolvedSurfaceWords[pixelIndex * 8U + 0U] = packOctahedralNormalSnorm16(bestNormal);
                scene.linearRadiancePixels[pixelIndex] = {bestRadiance, 1.0f};
            }
        }
    }
    return scene;
}

[[nodiscard]] bool verifyEmbeddedShadersContract() {
    constexpr std::array<const char*, 2U> expectedShaders{
        "shader/visibility-bitmask-occlusion/ComputeVisibilityBitmaskOcclusion.comp",
        "shader/visibility-bitmask-occlusion/FilterVisibilityBitmaskOcclusion.comp",
    };
    for (const char* resourceKey : expectedShaders) {
        if (render::findEmbeddedRenderResource(resourceKey).isEmpty()) {
            std::fprintf(stderr, "[visibility-bitmask-ao] Missing embedded shader: %s\n", resourceKey);
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyThinOccluderZeroHaloContract(render::device::GraphicsDevice& graphicsDevice,
                                                      VisibilityBitmaskOcclusionRenderer& renderer,
                                                      SDL_GPUComputePipeline* buildHiZPipeline) {
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t widthPixels = 320U;
    constexpr std::uint32_t heightPixels = 180U;
    constexpr float nearPlaneMeters = 0.2f;
    constexpr float farPlaneMeters = 2000.0f;
    constexpr float verticalFieldOfViewRadians = 55.0f * std::numbers::pi_v<float> / 180.0f;
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);

    engine::surfaceExplorer::SurfaceExplorerView view{};
    view.look = glm::normalize(glm::dvec3{0.0, -0.50, 0.866});
    view.right = glm::normalize(glm::cross(view.look, glm::dvec3{0.0, 1.0, 0.0}));
    const glm::dvec3 viewUp = glm::cross(view.right, view.look);
    const glm::vec3 cameraOrigin{0.0f, 2.20f, 0.0f};

    const VisibilityCameraFrameUniforms cameraFrame =
        buildVisibilityCameraFrameUniforms(view, viewUp, verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters,
                                           farPlaneMeters, widthPixels, heightPixels, std::nullopt);
    const glm::mat4 projection = engine::camera::computeReversedZProjectionMatrix(
        verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters, farPlaneMeters);
    const glm::mat4 viewProjection = projection * glm::lookAt(glm::vec3{0.0f}, glm::vec3(view.look), glm::vec3(viewUp));

    const SyntheticVisibilityScene scene =
        buildSyntheticScene(cameraFrame, cameraOrigin, widthPixels, heightPixels, widthPixels, heightPixels,
                            nearPlaneMeters, farPlaneMeters, true, false);
    SDL_GPUBuffer* depthBuffer = createUploadedStorageBuffer(
        gpuDevice, scene.depthBits.data(), static_cast<std::uint32_t>(scene.depthBits.size() * sizeof(std::uint32_t)));
    SDL_GPUBuffer* resolvedBuffer = createUploadedStorageBuffer(
        gpuDevice, scene.resolvedSurfaceWords.data(),
        static_cast<std::uint32_t>(scene.resolvedSurfaceWords.size() * sizeof(std::uint32_t)));
    HierarchicalDepthPyramidResources hiZResources{};
    const bool resourcesReady =
        depthBuffer != nullptr && resolvedBuffer != nullptr &&
        detail::ensureHiZPyramidResourcesAllocated(gpuDevice, widthPixels, heightPixels, hiZResources);
    if (!resourcesReady) {
        detail::releaseHiZPyramidResources(gpuDevice, hiZResources);
        if (depthBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, depthBuffer);
        }
        if (resolvedBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, resolvedBuffer);
        }
        return false;
    }

    renderer.invalidateHistory();
    render::world::SurfaceFrameIdentity identity{};
    identity.initialized = true;
    identity.liveOverlayRevision = 10U;

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    bool recorded = detail::recordHiZPyramidBuildPasses(commandBuffer, depthBuffer, buildHiZPipeline, hiZResources);
    recorded &= renderer.recordPass(VisibilityBitmaskOcclusionPassInputs{
        .commandBuffer = commandBuffer,
        .visibilityDepthBuffer = depthBuffer,
        .resolvedSurfaceBuffer = resolvedBuffer,
        .hierarchicalDepthPyramidTexture = hiZResources.pyramidTexture,
        .hierarchicalDepthPyramidMipCount = hiZResources.mipCount,
        .previousSceneColorTexture = nullptr,
        .cameraFrameUniforms = &cameraFrame,
        .currentViewProjection = viewProjection,
        .currentEyeProjectedMeters = cameraOrigin,
        .currentCameraLookUnit = glm::vec3(view.look),
        .currentCameraRightUnit = glm::vec3(view.right),
        .frameIdentity = identity,
        .enableMicroBounce = true,
        .enableTemporalRotation = false,
    });
    const bool submitted = recorded && SDL_SubmitGPUCommandBuffer(commandBuffer);
    renderer.finishSubmission(submitted);
    SDL_WaitForGPUIdle(gpuDevice);

    std::vector<glm::vec4> outputPixels;
    bool allFinite = false;
    const bool downloaded = submitted && downloadRgba16FloatTexture(gpuDevice, renderer.outputTexture(), widthPixels,
                                                                    heightPixels, outputPixels, allFinite);
    bool passed = false;
    if (downloaded && allFinite) {
        const glm::ivec2 openFlatPixel = projectWorldPointToViewportPixel(
            viewProjection, cameraOrigin, {-1.65f, 0.0f, 3.80f}, widthPixels, heightPixels);
        const glm::ivec2 behindThinLedgePixel = projectWorldPointToViewportPixel(
            viewProjection, cameraOrigin, {0.42f, 0.0f, 3.80f}, widthPixels, heightPixels);
        const OcclusionBounceStats flatStats =
            sampleRegionStats(outputPixels, widthPixels, widthPixels, heightPixels, openFlatPixel, 3);
        const OcclusionBounceStats behindLedgeStats =
            sampleRegionStats(outputPixels, widthPixels, widthPixels, heightPixels, behindThinLedgePixel, 2);

        passed = flatStats.meanOcclusion >= 0.98 && behindLedgeStats.meanOcclusion >= 0.95 &&
                 flatStats.meanRedBounce < 1.0e-4 && behindLedgeStats.meanRedBounce < 1.0e-4;
        std::printf("[visibility-bitmask-ao] flat-and-thin-ledge flatAO=%.4f behindThinLedgeAO=%.4f finite=%d\n",
                    flatStats.meanOcclusion, behindLedgeStats.meanOcclusion, allFinite ? 1 : 0);
    }

    detail::releaseHiZPyramidResources(gpuDevice, hiZResources);
    SDL_ReleaseGPUBuffer(gpuDevice, depthBuffer);
    SDL_ReleaseGPUBuffer(gpuDevice, resolvedBuffer);
    return passed;
}

[[nodiscard]] bool verifyCreviceOcclusionMicroBounceAndDrsContract(render::device::GraphicsDevice& graphicsDevice,
                                                                   VisibilityBitmaskOcclusionRenderer& renderer,
                                                                   SDL_GPUComputePipeline* buildHiZPipeline) {
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t backingWidthPixels = 640U;
    constexpr std::uint32_t backingHeightPixels = 360U;
    constexpr float nearPlaneMeters = 0.2f;
    constexpr float farPlaneMeters = 2000.0f;
    constexpr float verticalFieldOfViewRadians = 55.0f * std::numbers::pi_v<float> / 180.0f;
    const float aspectRatio = static_cast<float>(backingWidthPixels) / static_cast<float>(backingHeightPixels);

    engine::surfaceExplorer::SurfaceExplorerView view{};
    view.look = glm::normalize(glm::dvec3{0.46, -0.38, 0.80});
    view.right = glm::normalize(glm::cross(view.look, glm::dvec3{0.0, 1.0, 0.0}));
    const glm::dvec3 viewUp = glm::cross(view.right, view.look);
    const glm::vec3 cameraOrigin{-1.35f, 1.55f, 0.25f};
    const glm::mat4 projection = engine::camera::computeReversedZProjectionMatrix(
        verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters, farPlaneMeters);
    const glm::mat4 viewProjection = projection * glm::lookAt(glm::vec3{0.0f}, glm::vec3(view.look), glm::vec3(viewUp));

    SDL_GPUTexture* previousSceneColorTexture = render::device::createTexture2d(
        gpuDevice, backingWidthPixels, backingHeightPixels, visibilityBitmaskTextureFormat,
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COLOR_TARGET);
    HierarchicalDepthPyramidResources hiZResources{};
    if (previousSceneColorTexture == nullptr ||
        !detail::ensureHiZPyramidResourcesAllocated(gpuDevice, backingWidthPixels, backingHeightPixels, hiZResources)) {
        render::device::releaseTextureIfValid(gpuDevice, previousSceneColorTexture);
        detail::releaseHiZPyramidResources(gpuDevice, hiZResources);
        return false;
    }

    renderer.release();
    if (!renderer.initialize(graphicsDevice)) {
        render::device::releaseTextureIfValid(gpuDevice, previousSceneColorTexture);
        detail::releaseHiZPyramidResources(gpuDevice, hiZResources);
        return false;
    }

    render::world::SurfaceFrameIdentity identity{};
    identity.initialized = true;
    identity.liveOverlayRevision = 42U;

    const auto runViewportFrame = [&](std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                      std::uint64_t revision, OcclusionBounceStats& openFloorOut,
                                      OcclusionBounceStats& creviceCornerOut, bool& allFiniteOut,
                                      VisibilityBitmaskOcclusionTelemetry& telemetryOut) -> bool {
        const std::optional<SDL_Rect> activeViewport =
            (viewportWidthPixels < backingWidthPixels || viewportHeightPixels < backingHeightPixels)
                ? std::optional<SDL_Rect>{SDL_Rect{0, 0, static_cast<int>(viewportWidthPixels),
                                                   static_cast<int>(viewportHeightPixels)}}
                : std::nullopt;
        const VisibilityCameraFrameUniforms cameraFrame =
            buildVisibilityCameraFrameUniforms(view, viewUp, verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters,
                                               farPlaneMeters, backingWidthPixels, backingHeightPixels, activeViewport);
        const SyntheticVisibilityScene scene =
            buildSyntheticScene(cameraFrame, cameraOrigin, backingWidthPixels, backingHeightPixels, viewportWidthPixels,
                                viewportHeightPixels, nearPlaneMeters, farPlaneMeters, false, true);
        SDL_GPUBuffer* depthBuffer =
            createUploadedStorageBuffer(gpuDevice, scene.depthBits.data(),
                                        static_cast<std::uint32_t>(scene.depthBits.size() * sizeof(std::uint32_t)));
        SDL_GPUBuffer* resolvedBuffer = createUploadedStorageBuffer(
            gpuDevice, scene.resolvedSurfaceWords.data(),
            static_cast<std::uint32_t>(scene.resolvedSurfaceWords.size() * sizeof(std::uint32_t)));
        if (depthBuffer == nullptr || resolvedBuffer == nullptr) {
            if (depthBuffer != nullptr) {
                SDL_ReleaseGPUBuffer(gpuDevice, depthBuffer);
            }
            if (resolvedBuffer != nullptr) {
                SDL_ReleaseGPUBuffer(gpuDevice, resolvedBuffer);
            }
            return false;
        }
        identity.liveOverlayRevision = revision;

        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
        bool recorded = detail::recordHiZPyramidBuildPasses(commandBuffer, depthBuffer, buildHiZPipeline, hiZResources);
        recorded &= renderer.recordPass(VisibilityBitmaskOcclusionPassInputs{
            .commandBuffer = commandBuffer,
            .visibilityDepthBuffer = depthBuffer,
            .resolvedSurfaceBuffer = resolvedBuffer,
            .hierarchicalDepthPyramidTexture = hiZResources.pyramidTexture,
            .hierarchicalDepthPyramidMipCount = hiZResources.mipCount,
            .previousSceneColorTexture = previousSceneColorTexture,
            .cameraFrameUniforms = &cameraFrame,
            .currentViewProjection = viewProjection,
            .currentEyeProjectedMeters = cameraOrigin,
            .currentCameraLookUnit = glm::vec3(view.look),
            .currentCameraRightUnit = glm::vec3(view.right),
            .frameIdentity = identity,
            .enableMicroBounce = true,
            .enableTemporalRotation = false,
        });
        const bool submitted = recorded && SDL_SubmitGPUCommandBuffer(commandBuffer);
        renderer.finishSubmission(submitted);
        telemetryOut = renderer.telemetry();
        SDL_WaitForGPUIdle(gpuDevice);

        // Simulate the end of the current frame writing linear HDR scene radiance into activeSceneColorTarget.
        const bool uploadedRadiance =
            submitted && uploadRgba16FloatTexture(gpuDevice, previousSceneColorTexture, backingWidthPixels,
                                                  backingHeightPixels, scene.linearRadiancePixels);
        std::vector<glm::vec4> outputPixels;
        const bool downloaded =
            uploadedRadiance && downloadRgba16FloatTexture(gpuDevice, renderer.outputTexture(), backingWidthPixels,
                                                           backingHeightPixels, outputPixels, allFiniteOut);
        if (downloaded) {
            const glm::ivec2 openFloorPixel = projectWorldPointToViewportPixel(
                viewProjection, cameraOrigin, {-1.30f, 0.0f, 1.70f}, viewportWidthPixels, viewportHeightPixels);
            const glm::ivec2 creviceCornerPixel = projectWorldPointToViewportPixel(
                viewProjection, cameraOrigin, {0.16f, 0.0f, 2.95f}, viewportWidthPixels, viewportHeightPixels);
            openFloorOut = sampleRegionStats(outputPixels, backingWidthPixels, viewportWidthPixels,
                                             viewportHeightPixels, openFloorPixel, 2);
            creviceCornerOut = sampleRegionStats(outputPixels, backingWidthPixels, viewportWidthPixels,
                                                 viewportHeightPixels, creviceCornerPixel, 2);
        }

        SDL_ReleaseGPUBuffer(gpuDevice, depthBuffer);
        SDL_ReleaseGPUBuffer(gpuDevice, resolvedBuffer);
        return downloaded;
    };

    OcclusionBounceStats frame0Flat{};
    OcclusionBounceStats frame0Crevice{};
    OcclusionBounceStats frame1Flat{};
    OcclusionBounceStats frame1Crevice{};
    OcclusionBounceStats drs75Flat{};
    OcclusionBounceStats drs75Crevice{};
    OcclusionBounceStats drs60Flat{};
    OcclusionBounceStats drs60Crevice{};
    OcclusionBounceStats cameraCutFlat{};
    OcclusionBounceStats cameraCutCrevice{};
    bool finite0 = false;
    bool finite1 = false;
    bool finite75 = false;
    bool finite60 = false;
    bool finiteCut = false;
    VisibilityBitmaskOcclusionTelemetry telemetry0{};
    VisibilityBitmaskOcclusionTelemetry telemetry1{};
    VisibilityBitmaskOcclusionTelemetry telemetry75{};
    VisibilityBitmaskOcclusionTelemetry telemetry60{};
    VisibilityBitmaskOcclusionTelemetry telemetryCut{};

    const bool allRan = runViewportFrame(640U, 360U, 42U, frame0Flat, frame0Crevice, finite0, telemetry0) &&
                        runViewportFrame(640U, 360U, 42U, frame1Flat, frame1Crevice, finite1, telemetry1) &&
                        runViewportFrame(480U, 270U, 42U, drs75Flat, drs75Crevice, finite75, telemetry75) &&
                        runViewportFrame(384U, 216U, 42U, drs60Flat, drs60Crevice, finite60, telemetry60) &&
                        runViewportFrame(640U, 360U, 99U, cameraCutFlat, cameraCutCrevice, finiteCut, telemetryCut);

    const std::uint32_t finalAllocationCount = renderer.textureAllocationCount();
    render::device::releaseTextureIfValid(gpuDevice, previousSceneColorTexture);
    detail::releaseHiZPyramidResources(gpuDevice, hiZResources);

    const bool frame0Passed = finite0 && !telemetry0.previousSceneColorReprojected &&
                              frame0Flat.meanOcclusion >= 0.95 && frame0Crevice.meanOcclusion < 0.75 &&
                              frame0Crevice.meanRedBounce < 1.0e-4;
    const bool frame1BouncePassed =
        finite1 && telemetry1.previousSceneColorReprojected && frame1Flat.meanOcclusion >= 0.95 &&
        frame1Crevice.meanOcclusion < 0.75 && frame1Crevice.meanRedBounce > 0.06 &&
        frame1Crevice.meanRedBounce > frame1Crevice.meanBlueBounce * 2.5 && frame1Flat.meanRedBounce < 0.015;
    const bool drsPassed = finite75 && finite60 && telemetry75.previousSceneColorReprojected &&
                           telemetry60.previousSceneColorReprojected && finalAllocationCount == 1U &&
                           drs75Flat.meanOcclusion >= 0.95 && drs75Crevice.meanOcclusion < 0.75 &&
                           drs75Crevice.meanRedBounce > 0.05 && drs60Flat.meanOcclusion >= 0.95 &&
                           drs60Crevice.meanOcclusion < 0.75 && drs60Crevice.meanRedBounce > 0.05;
    const bool cameraCutResetPassed =
        finiteCut && !telemetryCut.previousSceneColorReprojected && cameraCutCrevice.meanRedBounce < 1.0e-4;

    std::printf("[visibility-bitmask-ao] crevice-and-bounce f0(flatAO=%.3f cornerAO=%.3f bounceR=%.4f) | "
                "f1(flatAO=%.3f cornerAO=%.3f bounceRGB=(%.3f,%.3f,%.3f)) | "
                "drs75(cornerAO=%.3f bounceR=%.3f) drs60(cornerAO=%.3f bounceR=%.3f) | "
                "cameraCutBounceR=%.4f allocations=%u\n",
                frame0Flat.meanOcclusion, frame0Crevice.meanOcclusion, frame0Crevice.meanRedBounce,
                frame1Flat.meanOcclusion, frame1Crevice.meanOcclusion, frame1Crevice.meanRedBounce,
                frame1Crevice.meanGreenBounce, frame1Crevice.meanBlueBounce, drs75Crevice.meanOcclusion,
                drs75Crevice.meanRedBounce, drs60Crevice.meanOcclusion, drs60Crevice.meanRedBounce,
                cameraCutCrevice.meanRedBounce, finalAllocationCount);
    return allRan && frame0Passed && frame1BouncePassed && drsPassed && cameraCutResetPassed;
}

[[nodiscard]] double measureVisibilityBitmaskOcclusion1280x720Milliseconds(
    render::device::GraphicsDevice& graphicsDevice, VisibilityBitmaskOcclusionRenderer& renderer,
    SDL_GPUComputePipeline* buildHiZPipeline) {
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t widthPixels = 1280U;
    constexpr std::uint32_t heightPixels = 720U;
    constexpr float nearPlaneMeters = 0.2f;
    constexpr float farPlaneMeters = 2000.0f;
    constexpr float verticalFieldOfViewRadians = 55.0f * std::numbers::pi_v<float> / 180.0f;

    engine::surfaceExplorer::SurfaceExplorerView view{};
    view.look = glm::normalize(glm::dvec3{0.46, -0.38, 0.80});
    view.right = glm::normalize(glm::cross(view.look, glm::dvec3{0.0, 1.0, 0.0}));
    const glm::dvec3 viewUp = glm::cross(view.right, view.look);
    const glm::vec3 cameraOrigin{-1.35f, 1.55f, 0.25f};
    const VisibilityCameraFrameUniforms cameraFrame =
        buildVisibilityCameraFrameUniforms(view, viewUp, verticalFieldOfViewRadians, 16.0f / 9.0f, nearPlaneMeters,
                                           farPlaneMeters, widthPixels, heightPixels, std::nullopt);
    const glm::mat4 projection = engine::camera::computeReversedZProjectionMatrix(
        verticalFieldOfViewRadians, 16.0f / 9.0f, nearPlaneMeters, farPlaneMeters);
    const glm::mat4 viewProjection = projection * glm::lookAt(glm::vec3{0.0f}, glm::vec3(view.look), glm::vec3(viewUp));

    const SyntheticVisibilityScene scene =
        buildSyntheticScene(cameraFrame, cameraOrigin, widthPixels, heightPixels, widthPixels, heightPixels,
                            nearPlaneMeters, farPlaneMeters, false, true);
    SDL_GPUBuffer* depthBuffer = createUploadedStorageBuffer(
        gpuDevice, scene.depthBits.data(), static_cast<std::uint32_t>(scene.depthBits.size() * sizeof(std::uint32_t)));
    SDL_GPUBuffer* resolvedBuffer = createUploadedStorageBuffer(
        gpuDevice, scene.resolvedSurfaceWords.data(),
        static_cast<std::uint32_t>(scene.resolvedSurfaceWords.size() * sizeof(std::uint32_t)));
    SDL_GPUTexture* previousSceneColorTexture =
        render::device::createTexture2d(gpuDevice, widthPixels, heightPixels, visibilityBitmaskTextureFormat,
                                        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COLOR_TARGET);
    HierarchicalDepthPyramidResources hiZResources{};
    if (depthBuffer == nullptr || resolvedBuffer == nullptr || previousSceneColorTexture == nullptr ||
        !uploadRgba16FloatTexture(gpuDevice, previousSceneColorTexture, widthPixels, heightPixels,
                                  scene.linearRadiancePixels) ||
        !detail::ensureHiZPyramidResourcesAllocated(gpuDevice, widthPixels, heightPixels, hiZResources)) {
        detail::releaseHiZPyramidResources(gpuDevice, hiZResources);
        render::device::releaseTextureIfValid(gpuDevice, previousSceneColorTexture);
        if (depthBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, depthBuffer);
        }
        if (resolvedBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, resolvedBuffer);
        }
        return 999.0;
    }

    render::world::SurfaceFrameIdentity identity{};
    identity.initialized = true;
    identity.liveOverlayRevision = 777U;

    // Build Hi-Z pyramid once and warm up GPU clocks so steady-state timing is immune to idle P-state ramp-up.
    {
        SDL_GPUCommandBuffer* setupCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        static_cast<void>(
            detail::recordHiZPyramidBuildPasses(setupCommands, depthBuffer, buildHiZPipeline, hiZResources));
        for (int warmup = 0; warmup < 12; ++warmup) {
            static_cast<void>(renderer.recordPass(VisibilityBitmaskOcclusionPassInputs{
                .commandBuffer = setupCommands,
                .visibilityDepthBuffer = depthBuffer,
                .resolvedSurfaceBuffer = resolvedBuffer,
                .hierarchicalDepthPyramidTexture = hiZResources.pyramidTexture,
                .hierarchicalDepthPyramidMipCount = hiZResources.mipCount,
                .previousSceneColorTexture = previousSceneColorTexture,
                .cameraFrameUniforms = &cameraFrame,
                .currentViewProjection = viewProjection,
                .currentEyeProjectedMeters = cameraOrigin,
                .currentCameraLookUnit = glm::vec3(view.look),
                .currentCameraRightUnit = glm::vec3(view.right),
                .frameIdentity = identity,
                .enableMicroBounce = true,
                .enableTemporalRotation = false,
            }));
            renderer.finishSubmission(true);
        }
        static_cast<void>(SDL_SubmitGPUCommandBuffer(setupCommands));
        SDL_WaitForGPUIdle(gpuDevice);
    }

    constexpr int iterationCount = 20;
    std::array<double, 3U> burstMilliseconds{999.0, 999.0, 999.0};
    for (double& sampleMilliseconds : burstMilliseconds) {
        SDL_GPUCommandBuffer* benchmarkCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        for (int iteration = 0; iteration < iterationCount; ++iteration) {
            static_cast<void>(renderer.recordPass(VisibilityBitmaskOcclusionPassInputs{
                .commandBuffer = benchmarkCommands,
                .visibilityDepthBuffer = depthBuffer,
                .resolvedSurfaceBuffer = resolvedBuffer,
                .hierarchicalDepthPyramidTexture = hiZResources.pyramidTexture,
                .hierarchicalDepthPyramidMipCount = hiZResources.mipCount,
                .previousSceneColorTexture = previousSceneColorTexture,
                .cameraFrameUniforms = &cameraFrame,
                .currentViewProjection = viewProjection,
                .currentEyeProjectedMeters = cameraOrigin,
                .currentCameraLookUnit = glm::vec3(view.look),
                .currentCameraRightUnit = glm::vec3(view.right),
                .frameIdentity = identity,
                .enableMicroBounce = true,
                .enableTemporalRotation = false,
            }));
            renderer.finishSubmission(true);
        }
        const auto started = std::chrono::steady_clock::now();
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(benchmarkCommands);
        if (fence != nullptr) {
            static_cast<void>(SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U));
            SDL_ReleaseGPUFence(gpuDevice, fence);
            sampleMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count() /
                static_cast<double>(iterationCount);
        }
    }
    std::sort(burstMilliseconds.begin(), burstMilliseconds.end());
    const double averageMilliseconds = burstMilliseconds[1U];

    detail::releaseHiZPyramidResources(gpuDevice, hiZResources);
    render::device::releaseTextureIfValid(gpuDevice, previousSceneColorTexture);
    SDL_ReleaseGPUBuffer(gpuDevice, depthBuffer);
    SDL_ReleaseGPUBuffer(gpuDevice, resolvedBuffer);
    return averageMilliseconds;
}

} // namespace

bool verifyVisibilityBitmaskOcclusionGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyEmbeddedShadersContract()) {
        return false;
    }

    SDL_GPUComputePipeline* buildHiZPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/BuildHiZMultiMip.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 5U,
        .uniformBufferCount = 1U,
        .threadCountX = 16U,
        .threadCountY = 16U,
        .threadCountZ = 1U,
    });
    VisibilityBitmaskOcclusionRenderer renderer;
    if (buildHiZPipeline == nullptr || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[visibility-bitmask-ao] Failed initializing VisibilityBitmaskOcclusionRenderer.\n");
        return false;
    }

    const bool thinOccluderZeroHaloOk = verifyThinOccluderZeroHaloContract(graphicsDevice, renderer, buildHiZPipeline);
    const bool creviceBounceAndDrsOk =
        verifyCreviceOcclusionMicroBounceAndDrsContract(graphicsDevice, renderer, buildHiZPipeline);
    const double gpuPassMilliseconds =
        measureVisibilityBitmaskOcclusion1280x720Milliseconds(graphicsDevice, renderer, buildHiZPipeline);
    const char* metalDebugLayerValue = std::getenv("MTL_DEBUG_LAYER");
    const bool metalValidationActive =
        graphicsDevice.gpuValidationEnabled() || (metalDebugLayerValue != nullptr && metalDebugLayerValue[0] == '1');
    const double performanceBudgetMilliseconds = metalValidationActive ? 0.85 : 0.45;
    const bool withinPerformanceBudget = gpuPassMilliseconds < performanceBudgetMilliseconds;

    std::printf("[visibility-bitmask-ao] 1280x720 GPU timing: compute+bilateral=%.3f ms (budget<%.2fms=%d, "
                "metalValidation=%d)\n",
                gpuPassMilliseconds, performanceBudgetMilliseconds, withinPerformanceBudget ? 1 : 0,
                metalValidationActive ? 1 : 0);

    renderer.release();
    return thinOccluderZeroHaloOk && creviceBounceAndDrsOk && withinPerformanceBudget;
}

} // namespace derivean::application::test
