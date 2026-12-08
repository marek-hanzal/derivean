#pragma once

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "surface/color/type/CameraSubmergenceState.hpp"
#include "sky/type/SkyDomeUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <numbers>
#include <vector>

namespace derivean::application::test {

class VacuumSkyCapture {
public:
    explicit VacuumSkyCapture(
        const render::device::GraphicsDevice& graphicsDevice,
        float verticalFieldOfViewRadians = std::numbers::pi_v<float> / 3.0f
    ) : graphicsDevice_(graphicsDevice), verticalFieldOfViewRadians_(verticalFieldOfViewRadians) {}

    VacuumSkyCapture(const VacuumSkyCapture&) = delete;
    VacuumSkyCapture& operator=(const VacuumSkyCapture&) = delete;

    ~VacuumSkyCapture() {
        SDL_GPUDevice* device = graphicsDevice_.deviceHandle();
        if (submergenceStorage_ != nullptr) SDL_ReleaseGPUBuffer(device, submergenceStorage_);
        if (readback_ != nullptr) SDL_ReleaseGPUTransferBuffer(device, readback_);
        if (target_ != nullptr) SDL_ReleaseGPUTexture(device, target_);
    }

    bool initialize(
        std::uint32_t imageSize, const render::world::CameraSubmergenceState& submergence = {},
        SDL_GPUBuffer* materialTable = nullptr
    ) {
        imageSize_ = imageSize;
        SDL_GPUDevice* device = graphicsDevice_.deviceHandle();
        SDL_GPUTextureCreateInfo textureInfo{};
        textureInfo.type = SDL_GPU_TEXTURETYPE_2D;
        textureInfo.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
        textureInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
        textureInfo.width = imageSize_;
        textureInfo.height = imageSize_;
        textureInfo.layer_count_or_depth = 1U;
        textureInfo.num_levels = 1U;
        target_ = SDL_CreateGPUTexture(device, &textureInfo);
        const SDL_GPUTransferBufferCreateInfo readbackInfo{
            SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, 4U * imageSize_ * imageSize_, 0U
        };
        readback_ = SDL_CreateGPUTransferBuffer(device, &readbackInfo);
        submergenceStorage_ = graphicsDevice_.createInitializedStorageBuffer(
            SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, &submergence, sizeof(submergence)
        );
        materialTable_ = materialTable != nullptr ? materialTable : submergenceStorage_;
        pipeline_ = graphicsDevice_.acquireCachedGraphicsPipeline(
            "test/sky-dome-capture", textureInfo.format, [&](SDL_GPUDevice* pipelineDevice) {
                SDL_GPUShader* vertexShader = graphicsDevice_.createEmbeddedShader(
                    {"shader/world/SkyDome.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0U, 0U, 1U}
                );
                SDL_GPUShader* fragmentShader = graphicsDevice_.createEmbeddedShader(
                    {"shader/world/SkyDome.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0U, 2U, 1U}
                );
                SDL_GPUGraphicsPipeline* pipeline = nullptr;
                if (vertexShader != nullptr && fragmentShader != nullptr) {
                    const SDL_GPUColorTargetDescription colorTarget{.format = textureInfo.format};
                    SDL_GPUGraphicsPipelineCreateInfo pipelineInfo{};
                    pipelineInfo.vertex_shader = vertexShader;
                    pipelineInfo.fragment_shader = fragmentShader;
                    pipelineInfo.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
                    pipelineInfo.target_info.color_target_descriptions = &colorTarget;
                    pipelineInfo.target_info.num_color_targets = 1U;
                    pipeline = SDL_CreateGPUGraphicsPipeline(pipelineDevice, &pipelineInfo);
                }
                if (fragmentShader != nullptr) SDL_ReleaseGPUShader(pipelineDevice, fragmentShader);
                if (vertexShader != nullptr) SDL_ReleaseGPUShader(pipelineDevice, vertexShader);
                return pipeline;
            }
        );
        return target_ != nullptr && readback_ != nullptr && submergenceStorage_ != nullptr && pipeline_ != nullptr;
    }

    bool render(
        glm::vec3 direction,
        glm::vec2 shiftPixels,
        std::vector<std::uint8_t>* image,
        double& milliseconds,
        float exposureScale = 1.48f
    ) const {
        glm::mat4 projection = engine::camera::computeReversedZProjectionMatrix(
            verticalFieldOfViewRadians_, 1.0f, 0.08f, 20'000'000.0f
        );
        // An off-center projection translates the same perspective image by the requested fraction of a pixel.
        projection[2][0] -= 2.0f * shiftPixels.x / static_cast<float>(imageSize_);
        projection[2][1] += 2.0f * shiftPixels.y / static_cast<float>(imageSize_);
        const glm::mat4 view = glm::lookAtRH(glm::vec3{0.0f}, direction, glm::vec3{0.0f, 1.0f, 0.0f});
        render::world::SkyDomeUniforms uniforms{};
        uniforms.cameraRelativeInverseViewProjection = glm::inverse(projection * view);
        uniforms.sunDirectionAndSolarScale = {0.0f, 1.0f, 0.0f, 0.0f};
        uniforms.celestialBasisEastOrAxisX = {1.0f, 0.0f, 0.0f, 0.0f};
        uniforms.celestialBasisUpOrAxisY = {0.0f, 1.0f, 0.0f, 0.0f};
        uniforms.celestialBasisSouthOrAxisZ = {0.0f, 0.0f, 1.0f, 0.0f};
        uniforms.atmosphereAndExposure = {0.0f, exposureScale, 1.0f, 0.0f};
        return render(uniforms, image, milliseconds);
    }

    bool render(
        const render::world::SkyDomeUniforms& uniforms, std::vector<std::uint8_t>* image, double& milliseconds
    ) const {
        SDL_GPUDevice* device = graphicsDevice_.deviceHandle();
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
        if (commandBuffer == nullptr) return false;
        const SDL_GPUColorTargetInfo targetInfo{
            .texture = target_, .load_op = SDL_GPU_LOADOP_CLEAR, .store_op = SDL_GPU_STOREOP_STORE
        };
        SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, &targetInfo, 1U, nullptr);
        if (renderPass == nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            return false;
        }
        SDL_BindGPUGraphicsPipeline(renderPass, pipeline_);
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
        SDL_GPUBuffer* storage[]{materialTable_, submergenceStorage_};
        SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, storage, 2U);
        SDL_DrawGPUPrimitives(renderPass, 3U, 1U, 0U, 0U);
        SDL_EndGPURenderPass(renderPass);
        if (image != nullptr) {
            SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
            if (copyPass == nullptr) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                return false;
            }
            const SDL_GPUTextureRegion region{.texture = target_, .w = imageSize_, .h = imageSize_, .d = 1U};
            const SDL_GPUTextureTransferInfo destination{
                .transfer_buffer = readback_, .pixels_per_row = imageSize_, .rows_per_layer = imageSize_
            };
            SDL_DownloadFromGPUTexture(copyPass, &region, &destination);
            SDL_EndGPUCopyPass(copyPass);
        }

        const auto start = std::chrono::steady_clock::now();
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) return false;
        const bool finished = SDL_WaitForGPUFences(device, true, &fence, 1U);
        milliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        SDL_ReleaseGPUFence(device, fence);
        if (!finished || image == nullptr) return finished;
        const void* pixels = SDL_MapGPUTransferBuffer(device, readback_, false);
        if (pixels == nullptr) return false;
        image->resize(4U * imageSize_ * imageSize_);
        std::memcpy(image->data(), pixels, image->size());
        SDL_UnmapGPUTransferBuffer(device, readback_);
        return true;
    }

private:
    const render::device::GraphicsDevice& graphicsDevice_;
    const float verticalFieldOfViewRadians_;
    SDL_GPUGraphicsPipeline* pipeline_ = nullptr; // Device cache owns this handle.
    SDL_GPUTexture* target_ = nullptr;
    SDL_GPUTransferBuffer* readback_ = nullptr;
    SDL_GPUBuffer* materialTable_ = nullptr;
    SDL_GPUBuffer* submergenceStorage_ = nullptr;
    std::uint32_t imageSize_ = 0;
};

} // namespace derivean::application::test
