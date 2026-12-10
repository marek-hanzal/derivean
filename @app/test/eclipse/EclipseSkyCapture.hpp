#pragma once

#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"
#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::application::test {

class EclipseSkyCapture {
public:
    static constexpr int width = 1440;
    static constexpr int height = 900;

    explicit EclipseSkyCapture(const render::device::GraphicsDevice& device) : graphicsDevice_(device) {}
    EclipseSkyCapture(const EclipseSkyCapture&) = delete;
    EclipseSkyCapture& operator=(const EclipseSkyCapture&) = delete;
    ~EclipseSkyCapture() {
        const auto device = graphicsDevice_.deviceHandle();
        if (color_) SDL_ReleaseGPUTexture(device, color_);
        if (depth_) SDL_ReleaseGPUTexture(device, depth_);
        if (download_) SDL_ReleaseGPUTransferBuffer(device, download_);
    }

    [[nodiscard]] bool initialize() {
        const auto device = graphicsDevice_.deviceHandle();
        pipeline_ = render::world::acquirePlanetSurfacePipeline(graphicsDevice_, true);
        const SDL_GPUTextureCreateInfo colorInformation{
            .type = SDL_GPU_TEXTURETYPE_2D, .format = graphicsDevice_.swapchainFormat(),
            .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET, .width = width, .height = height,
            .layer_count_or_depth = 1U, .num_levels = 1U, .sample_count = SDL_GPU_SAMPLECOUNT_1};
        const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, width * height * 4U, 0U};
        color_ = SDL_CreateGPUTexture(device, &colorInformation);
        download_ = SDL_CreateGPUTransferBuffer(device, &transferInformation);
        auto depthInformation = colorInformation;
        depthInformation.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
        depthInformation.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
        depth_ = SDL_CreateGPUTexture(device, &depthInformation);
        return pipeline_ && color_ && download_ && depth_ && textures_.initialize(graphicsDevice_);
    }

    [[nodiscard]] bool capture(const render::world::SpaceSkyLayout& sky, glm::vec3 direction, float verticalFieldOfViewRadians, float exposureScale = 0.94f) {
        const auto device = graphicsDevice_.deviceHandle();
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (!commands) return false;
        const auto fail = [&] {
            SDL_CancelGPUCommandBuffer(commands);
            return false;
        };
        const SDL_GPUColorTargetInfo color{.texture = color_, .load_op = SDL_GPU_LOADOP_CLEAR, .store_op = SDL_GPU_STOREOP_STORE};
        const SDL_GPUDepthStencilTargetInfo depth{
            .texture = depth_, .clear_depth = 0.0f, .load_op = SDL_GPU_LOADOP_CLEAR, .store_op = SDL_GPU_STOREOP_DONT_CARE};
        auto* pass = SDL_BeginGPURenderPass(commands, &color, 1U, &depth);
        if (!pass) return fail();
        const glm::vec3 vertical = std::abs(direction.y) > 0.9f ? glm::vec3{1.0f, 0.0f, 0.0f} : glm::vec3{0.0f, 1.0f, 0.0f};
        const auto right = glm::normalize(glm::cross(direction, vertical));
        const auto up = glm::cross(right, direction);
        const float tangent = std::tan(0.5f * verticalFieldOfViewRadians);
        const render::world::PlanetSurfaceSkyUniforms uniforms{
            {direction, exposureScale}, {right * (tangent * width / height), 0.0f}, {up * tangent, 0.0f}, sky,
        };
        SDL_BindGPUGraphicsPipeline(pass, pipeline_);
        textures_.bind(pass);
        SDL_PushGPUVertexUniformData(commands, 0U, &uniforms, sizeof(uniforms));
        SDL_PushGPUFragmentUniformData(commands, 0U, &uniforms, sizeof(uniforms));
        SDL_DrawGPUPrimitives(pass, 3U, 1U, 0U, 0U);
        SDL_EndGPURenderPass(pass);
        auto* copyPass = SDL_BeginGPUCopyPass(commands);
        if (!copyPass) return fail();
        const SDL_GPUTextureRegion source{.texture = color_, .w = width, .h = height, .d = 1U};
        const SDL_GPUTextureTransferInfo destination{.transfer_buffer = download_, .pixels_per_row = width, .rows_per_layer = height};
        SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
        SDL_EndGPUCopyPass(copyPass);
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        if (!fence) return false;
        const bool finished = SDL_WaitForGPUFences(device, true, &fence, 1U);
        SDL_ReleaseGPUFence(device, fence);
        if (!finished) return false;
        pixels_.resize(width * height * 4U);
        const auto* pixels = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, download_, false));
        if (!pixels) return false;
        std::copy_n(pixels, pixels_.size(), pixels_.begin());
        SDL_UnmapGPUTransferBuffer(device, download_);
        return true;
    }

    [[nodiscard]] unsigned brightness(int column, int row) const noexcept {
        const auto* color = pixels_.data() + (row * width + column) * 4;
        return (unsigned(color[0]) + color[1] + color[2]) / 3U;
    }

    [[nodiscard]] bool save(const std::filesystem::path& path) {
        const auto format = graphicsDevice_.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ?
            SDL_PIXELFORMAT_BGRA32 : SDL_PIXELFORMAT_RGBA32;
        auto* surface = SDL_CreateSurfaceFrom(width, height, format, pixels_.data(), width * 4);
        if (!surface) return false;
        const bool saved = SDL_SaveBMP(surface, path.string().c_str());
        SDL_DestroySurface(surface);
        return saved;
    }

private:
    const render::device::GraphicsDevice& graphicsDevice_;
    render::world::SpaceSkyTextures textures_;
    SDL_GPUGraphicsPipeline* pipeline_ = nullptr;
    SDL_GPUTexture* color_ = nullptr;
    SDL_GPUTexture* depth_ = nullptr;
    SDL_GPUTransferBuffer* download_ = nullptr;
    std::vector<std::uint8_t> pixels_;
};

} // namespace derivean::application::test
