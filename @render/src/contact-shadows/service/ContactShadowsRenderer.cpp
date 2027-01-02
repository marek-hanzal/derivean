#include "contact-shadows/service/ContactShadowsRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::render::contactShadows {
namespace {

[[nodiscard]] constexpr std::uint32_t computeContactShadowGroupCount(std::uint32_t extentPixels) noexcept {
    return (extentPixels + contactShadowComputeThreadGroupSize - 1U) / contactShadowComputeThreadGroupSize;
}

[[nodiscard]] float evaluateSmoothstep(float edgeZero, float edgeOne, float value) noexcept {
    const float normalized = std::clamp((value - edgeZero) / std::max(edgeOne - edgeZero, 1.0e-6f), 0.0f, 1.0f);
    return normalized * normalized * (3.0f - 2.0f * normalized);
}

} // namespace

ContactShadowsRenderer::~ContactShadowsRenderer() {
    release();
}

void ContactShadowsRenderer::releaseTargetTexture() noexcept {
    if (device_ != nullptr && outputTexture_ != nullptr) {
        SDL_ReleaseGPUTexture(device_, outputTexture_);
    }
    outputTexture_ = nullptr;
    widthPixels_ = 0U;
    heightPixels_ = 0U;
}

void ContactShadowsRenderer::release() noexcept {
    releaseTargetTexture();
    device_ = nullptr;
    computePipeline_ = nullptr;
}

bool ContactShadowsRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (isInitialized()) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        release();
        return false;
    }
    computePipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/contact-shadows/ComputeContactShadowsAndBentNormals.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = contactShadowComputeThreadGroupSize,
        .threadCountY = contactShadowComputeThreadGroupSize,
        .threadCountZ = 1U,
    });
    if (computePipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

bool ContactShadowsRenderer::ensureResources(std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept {
    if (device_ == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    if (outputTexture_ != nullptr && widthPixels_ == widthPixels && heightPixels_ == heightPixels) {
        return true;
    }
    releaseTargetTexture();
    const SDL_GPUTextureCreateInfo textureInformation{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = contactShadowTextureFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    outputTexture_ = SDL_CreateGPUTexture(device_, &textureInformation);
    if (outputTexture_ == nullptr) {
        return false;
    }
    widthPixels_ = widthPixels;
    heightPixels_ = heightPixels;
    return true;
}

void ContactShadowsRenderer::dispatchIntoComputePass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePass* computePass, SDL_GPUBuffer* visibilityDepthBuffer,
    SDL_GPUBuffer* resolvedSurfaceBuffer, const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const ContactShadowsUniforms& contactUniforms) const noexcept {
    if (commandBuffer == nullptr || computePass == nullptr || computePipeline_ == nullptr ||
        visibilityDepthBuffer == nullptr || resolvedSurfaceBuffer == nullptr) {
        return;
    }
    const std::uint32_t viewportWidthPixels = cameraFrameUniforms.viewportExtentAndReserved.x;
    const std::uint32_t viewportHeightPixels = cameraFrameUniforms.viewportExtentAndReserved.y;
    const std::array<SDL_GPUBuffer*, 2U> readOnlyBuffers{visibilityDepthBuffer, resolvedSurfaceBuffer};
    SDL_BindGPUComputePipeline(computePass, computePipeline_);
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, readOnlyBuffers.data(),
                                     static_cast<std::uint32_t>(readOnlyBuffers.size()));
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &contactUniforms, sizeof(contactUniforms));
    SDL_DispatchGPUCompute(computePass, computeContactShadowGroupCount(viewportWidthPixels),
                           computeContactShadowGroupCount(viewportHeightPixels), 1U);
}

bool ContactShadowsRenderer::recordPassWithUniforms(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* visibilityDepthBuffer, SDL_GPUBuffer* resolvedSurfaceBuffer,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const ContactShadowsUniforms& contactUniforms) noexcept {
    if (!isInitialized() || commandBuffer == nullptr || visibilityDepthBuffer == nullptr ||
        resolvedSurfaceBuffer == nullptr) {
        return false;
    }
    const std::uint32_t targetWidthPixels = cameraFrameUniforms.targetAndViewportDimensions.x;
    const std::uint32_t targetHeightPixels = cameraFrameUniforms.targetAndViewportDimensions.y;
    const std::uint32_t viewportWidthPixels = cameraFrameUniforms.viewportExtentAndReserved.x;
    const std::uint32_t viewportHeightPixels = cameraFrameUniforms.viewportExtentAndReserved.y;
    if (viewportWidthPixels == 0U || viewportHeightPixels == 0U ||
        !ensureResources(targetWidthPixels, targetHeightPixels)) {
        return false;
    }

    const SDL_GPUStorageTextureReadWriteBinding outputBinding{outputTexture_, 0U, 0U, false, 0U, 0U, 0U};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, &outputBinding, 1U, nullptr, 0U);
    if (computePass == nullptr) {
        return false;
    }
    dispatchIntoComputePass(commandBuffer, computePass, visibilityDepthBuffer, resolvedSurfaceBuffer,
                            cameraFrameUniforms, contactUniforms);
    SDL_EndGPUComputePass(computePass);
    return true;
}

bool ContactShadowsRenderer::prepareForComputeDispatch(
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms, bool enableContactShadows, bool enableBentNormals,
    ContactShadowsUniforms& contactUniformsOut) noexcept {
    if (!isInitialized()) {
        return false;
    }
    const std::uint32_t targetWidthPixels = cameraFrameUniforms.targetAndViewportDimensions.x;
    const std::uint32_t targetHeightPixels = cameraFrameUniforms.targetAndViewportDimensions.y;
    const std::uint32_t viewportWidthPixels = cameraFrameUniforms.viewportExtentAndReserved.x;
    const std::uint32_t viewportHeightPixels = cameraFrameUniforms.viewportExtentAndReserved.y;
    if (viewportWidthPixels == 0U || viewportHeightPixels == 0U ||
        !ensureResources(targetWidthPixels, targetHeightPixels)) {
        return false;
    }
    const glm::vec3 rawSunDirection{surfaceUniforms.localSunAndCellsPerSide.x,
                                    surfaceUniforms.localSunAndCellsPerSide.y,
                                    surfaceUniforms.localSunAndCellsPerSide.z};
    const float sunDirectionLength = glm::length(rawSunDirection);
    const glm::vec3 sunDirectionUnit =
        sunDirectionLength > 1.0e-5f ? (rawSunDirection / sunDirectionLength) : glm::vec3{0.0f, 1.0f, 0.0f};
    const glm::vec3 observerPosition{surfaceUniforms.localObserverAndSolarRadiusRadians.x,
                                     surfaceUniforms.localObserverAndSolarRadiusRadians.y,
                                     surfaceUniforms.localObserverAndSolarRadiusRadians.z};
    const float observerRadius = glm::length(observerPosition);
    const glm::vec3 radialUpUnit =
        observerRadius > 1.0e-3f ? (observerPosition / observerRadius) : glm::vec3{0.0f, 1.0f, 0.0f};
    const float sunZenithCosine = glm::dot(radialUpUnit, sunDirectionUnit);
    const float sunHorizonFactor = (surfaceUniforms.solarIrradianceAndLightingOptions.x > 1.0e-4f)
                                       ? evaluateSmoothstep(-0.02f, 0.05f, sunZenithCosine)
                                       : 0.0f;
    const std::uint32_t enabledFlags = (enableContactShadows ? 1U : 0U) | (enableBentNormals ? 2U : 0U);
    contactUniformsOut = ContactShadowsUniforms{
        .viewProjection = surfaceUniforms.viewProjection,
        .sunDirectionAndFadeEndMeters = {sunDirectionUnit, defaultContactShadowFadeEndMeters},
        .contactShadowParameters =
            {
                defaultContactShadowRayLengthScale,
                defaultContactShadowThicknessScale,
                defaultBentNormalWorldRadiusMeters,
                static_cast<float>(enabledFlags),
            },
        .radialUpAndSunHorizonFactor = {radialUpUnit, sunHorizonFactor},
    };
    return true;
}

bool ContactShadowsRenderer::recordPass(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* visibilityDepthBuffer,
                                        SDL_GPUBuffer* resolvedSurfaceBuffer,
                                        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                        const world::PlanetSurfaceUniforms& surfaceUniforms, bool enableContactShadows,
                                        bool enableBentNormals) noexcept {
    ContactShadowsUniforms contactUniforms{};
    if (!prepareForComputeDispatch(cameraFrameUniforms, surfaceUniforms, enableContactShadows, enableBentNormals,
                                   contactUniforms)) {
        return false;
    }
    return recordPassWithUniforms(commandBuffer, visibilityDepthBuffer, resolvedSurfaceBuffer, cameraFrameUniforms,
                                  contactUniforms);
}

} // namespace derivean::render::contactShadows
