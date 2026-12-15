#include "voxel-render/fn/ResolveFlightCoverage.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "flight-coverage/schema/FlightCoverageBudget.hpp"
#include "opaque/fn/OpaquePass.hpp"
#include <array>

namespace derivean::render {
bool resolveFlightCoverage(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                           const FlightCoverageAtlas& atlas) {
    auto* pipeline =
        graphics.acquireCachedGraphicsPipeline("flight/resolve", graphics.swapchainFormat(), [&](SDL_GPUDevice*) {
            return createOpaquePipeline(
                graphics, {"shader/voxel-render/ResolveFlightCoverage.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0},
                {"shader/voxel-render/ResolveFlightCoverage.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 2, 0, 1}, {},
                DepthOrder::nearAtOne, OpaqueOutput::colorOnly);
        });
    if (!pipeline) {
        return false;
    }
    SDL_GPUColorTargetInfo target{};
    target.texture = image;
    target.load_op = SDL_GPU_LOADOP_LOAD;
    target.store_op = SDL_GPU_STOREOP_STORE;
    auto* pass = SDL_BeginGPURenderPass(commands, &target, 1, nullptr);
    if (!pass) {
        return false;
    }
    SDL_BindGPUGraphicsPipeline(pass, pipeline);
    const SDL_GPUTextureSamplerBinding bindings[]{{atlas.samples.get(), atlas.sampler.get()},
                                                  {atlas.background.get(), atlas.sampler.get()}};
    SDL_BindGPUFragmentSamplers(pass, 0, bindings, 2);
    constexpr FlightCoverageBudget budget{};
    static_assert(FlightCoverageBudget::samplesPerAxis == 4);
    for (const auto& rectangle : atlas.plan.rectangles) {
        const auto [left, top, width, height] = rectangle.drawable;
        setOpaqueViewport(
            pass, {static_cast<int>(left), static_cast<int>(top), static_cast<int>(width), static_cast<int>(height)});
        const std::array mapping{static_cast<float>(rectangle.atlas.leftPixels) - 4.f * left,
                                 static_cast<float>(rectangle.atlas.topPixels) - 4.f * top,
                                 1.f / budget.atlasWidthPixels, 1.f / budget.atlasHeightPixels};
        SDL_PushGPUFragmentUniformData(commands, 0, mapping.data(), sizeof(mapping));
        SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
    }
    SDL_EndGPURenderPass(pass);
    return true;
}
} // namespace derivean::render
