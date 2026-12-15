#include "flight-terrain/FlightControls.hpp"
#include <algorithm>
#include <cstdio>

namespace derivean::application::test::flightTerrain {
namespace {
// Keep setup, compilation, allocation and download out of the samples. A fence measures submission,
// queue and backend latency too. This is not a GPU timestamp for a single shader.
void measure(GraphicsDevice& graphics, const Coverage& coverage, unsigned width, unsigned height) {
    const auto view = checked(engine::camera::projectFlight({{0, -0.5, 0.125}, {1, 0, 0}, {0, 0, 1}},
                                                            coverage.source.revision, {0, 0, width, height}));
    const auto terrain = prepare(coverage);
    require(terrain->lightSurfaces && !terrain->lightSurfaces->empty(), "no active lighting candidates");
    auto control = *terrain;
    control.lightSurfaces.reset();
    auto* device = graphics.deviceHandle();
    PresentedFrame frame;
    auto* target = frame.prepare(device, graphics.swapchainFormat(), width, height);
    require(target && render::prepareFlightDraw(graphics, width, height, view, *terrain), SDL_GetError());
    const render::VoxelLighting illumination{160000, {0, -1, 1}, 10000};
    using Clock = std::chrono::steady_clock;
    constexpr int repetitions = 17;
    std::array<std::array<double, repetitions>, 2> recording{}, submission{};
    for (int pair = -2; pair < repetitions; ++pair) {
        for (unsigned index = 0; index < 2; ++index) {
            const auto& scene = index ? *terrain : control;
            std::unique_ptr<SDL_GPUCommandBuffer, decltype(&SDL_CancelGPUCommandBuffer)> commands(
                SDL_AcquireGPUCommandBuffer(device), SDL_CancelGPUCommandBuffer);
            require(commands != nullptr, SDL_GetError());
            SDL_GPUColorTargetInfo color{};
            color.texture = target;
            color.load_op = SDL_GPU_LOADOP_CLEAR;
            color.store_op = SDL_GPU_STOREOP_STORE;
            auto* clear = SDL_BeginGPURenderPass(commands.get(), &color, 1, nullptr);
            require(clear != nullptr, SDL_GetError());
            SDL_EndGPURenderPass(clear);
            const auto start = Clock::now();
            require(
                render::recordFlightDraw(graphics, commands.get(), target, width, height, view, scene, illumination),
                "terrain timing draw failed");
            const auto recorded = Clock::now();
            auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands.release());
            require(fence != nullptr, SDL_GetError());
            const bool ready = SDL_WaitForGPUFences(device, true, &fence, 1);
            const auto complete = Clock::now();
            SDL_ReleaseGPUFence(device, fence);
            require(ready, SDL_GetError());
            if (pair >= 0) {
                recording[index][pair] = std::chrono::duration<double, std::milli>(recorded - start).count();
                submission[index][pair] = std::chrono::duration<double, std::milli>(complete - recorded).count();
            }
        }
    }
    for (unsigned index = 0; index < 2; ++index) {
        std::ranges::sort(recording[index]);
        std::ranges::sort(submission[index]);
        std::printf("[terrain-lighting] %ux%u | %zu triangles %zu sources %zu B CPU storage | %d samples | CPU record "
                    "median %.4f ms "
                    "| submit-to-fence median %.4f max %.4f ms\n",
                    width, height, coverage.triangleCount, index ? terrain->lightSurfaces->size() : 0,
                    index ? terrain->lightSurfaces->capacity() * sizeof(render::LightSurface) : 0, repetitions,
                    recording[index][repetitions / 2], submission[index][repetitions / 2], submission[index].back());
    }
}
} // namespace

void measureTerrainLighting(GraphicsDevice& graphics, const Coverage& coverage) {
    measure(graphics, coverage, 1440, 900);
    measure(graphics, coverage, 3456, 2168);
}
} // namespace derivean::application::test::flightTerrain
