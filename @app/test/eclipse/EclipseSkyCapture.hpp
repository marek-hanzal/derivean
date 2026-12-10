#pragma once

#include "OffscreenGpuReadbackTarget.hpp"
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

    explicit EclipseSkyCapture(const render::device::GraphicsDevice& device) : graphicsDevice_(device) {
    }

    [[nodiscard]] bool initialize() {
        pipeline_ = render::world::acquirePlanetSurfacePipeline(graphicsDevice_, true);
        return pipeline_ != nullptr && readbackTarget_.initialize(graphicsDevice_, width, height, true) &&
               textures_.initialize(graphicsDevice_);
    }

    [[nodiscard]] bool capture(const render::world::SpaceSkyLayout& sky, glm::vec3 direction,
                               float verticalFieldOfViewRadians, float exposureScale = 0.94f) {
        auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice_.deviceHandle());
        if (commands == nullptr) {
            return false;
        }
        const auto fail = [&] {
            SDL_CancelGPUCommandBuffer(commands);
            return false;
        };
        const SDL_GPUColorTargetInfo color{
            .texture = readbackTarget_.colorTexture(),
            .load_op = SDL_GPU_LOADOP_CLEAR,
            .store_op = SDL_GPU_STOREOP_STORE,
        };
        const SDL_GPUDepthStencilTargetInfo depth{
            .texture = readbackTarget_.depthTexture(),
            .clear_depth = 0.0f,
            .load_op = SDL_GPU_LOADOP_CLEAR,
            .store_op = SDL_GPU_STOREOP_DONT_CARE,
        };
        auto* pass = SDL_BeginGPURenderPass(commands, &color, 1U, &depth);
        if (pass == nullptr) {
            return fail();
        }
        const glm::vec3 vertical =
            std::abs(direction.y) > 0.9f ? glm::vec3{1.0f, 0.0f, 0.0f} : glm::vec3{0.0f, 1.0f, 0.0f};
        const auto right = glm::normalize(glm::cross(direction, vertical));
        const auto up = glm::cross(right, direction);
        const float tangent = std::tan(0.5f * verticalFieldOfViewRadians);
        const render::world::PlanetSurfaceSkyUniforms uniforms{
            {direction, exposureScale},
            {right * (tangent * width / height), 0.0f},
            {up * tangent, 0.0f},
            sky,
        };
        SDL_BindGPUGraphicsPipeline(pass, pipeline_);
        textures_.bind(pass);
        SDL_PushGPUVertexUniformData(commands, 0U, &uniforms, sizeof(uniforms));
        SDL_PushGPUFragmentUniformData(commands, 0U, &uniforms, sizeof(uniforms));
        SDL_DrawGPUPrimitives(pass, 3U, 1U, 0U, 0U);
        SDL_EndGPURenderPass(pass);
        if (!readbackTarget_.recordDownload(commands)) {
            return fail();
        }
        if (!readbackTarget_.submitAndWait(commands)) {
            return false;
        }
        pixels_.resize(width * height * 4U);
        const auto* mappedPixels = readbackTarget_.mapPixels();
        if (mappedPixels == nullptr) {
            return false;
        }
        std::copy_n(mappedPixels, pixels_.size(), pixels_.begin());
        readbackTarget_.unmapPixels();
        return true;
    }

    [[nodiscard]] unsigned brightness(int column, int row) const noexcept {
        const auto* color = pixels_.data() + (row * width + column) * 4;
        return (unsigned(color[0]) + color[1] + color[2]) / 3U;
    }

    [[nodiscard]] bool save(const std::filesystem::path& path) {
        const auto format = graphicsDevice_.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM
                                ? SDL_PIXELFORMAT_BGRA32
                                : SDL_PIXELFORMAT_RGBA32;
        auto* surface = SDL_CreateSurfaceFrom(width, height, format, pixels_.data(), width * 4);
        if (surface == nullptr) {
            return false;
        }
        const bool saved = SDL_SaveBMP(surface, path.string().c_str());
        SDL_DestroySurface(surface);
        return saved;
    }

  private:
    const render::device::GraphicsDevice& graphicsDevice_;
    render::world::SpaceSkyTextures textures_;
    OffscreenGpuReadbackTarget readbackTarget_;
    SDL_GPUGraphicsPipeline* pipeline_ = nullptr;
    std::vector<std::uint8_t> pixels_;
};

} // namespace derivean::application::test
