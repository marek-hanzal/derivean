#include "voxel-render/fn/FlightCoverageAtlas.hpp"
#include "flight-coverage/fn/PlanFlightCoverage.hpp"
#include "voxel-render/schema/FlightTransfer.hpp"
#include <utility>

namespace derivean::render {
namespace {
constexpr FlightCoverageBudget budget{};
constexpr auto scale = FlightCoverageBudget::samplesPerAxis;
constexpr auto samples = budget.atlasWidthPixels * budget.atlasHeightPixels;
constexpr auto bytes = samples * (8U + 4U) + samples / (scale * scale) * 4U;
} // namespace

bool selectFlightCoverageAtlas(FlightCoverageAtlas& atlas, const FlightCoverageAtlas* previous,
                               const FlightCoveragePlan* published, SDL_GPUTextureFormat format,
                               const engine::camera::FlightView& view, const FlightTerrain& terrain,
                               FlightTransfer& transfer, std::size_t remainingBytes) {
    if (format == SDL_GPU_TEXTUREFORMAT_INVALID) {
        return true;
    }
    if (remainingBytes < bytes) {
        atlas.plan.view = view;
        atlas.plan.budgetExceeded = true;
        return true;
    }
    auto plan = planFlightCoverage(view, terrain, budget, published);
    if (!plan) {
        return SDL_SetError("%s", plan.error().c_str());
    }
    if (!plan->rectangles.empty()) {
        transfer.residentBytes += bytes;
        if (previous && previous->format == format) {
            atlas.samples = previous->samples;
            atlas.depth = previous->depth;
            atlas.background = previous->background;
            atlas.sampler = previous->sampler;
            atlas.nearer = previous->nearer;
            atlas.format = previous->format;
            transfer.retainedBytes += bytes;
        }
    }
    atlas.plan = std::move(*plan);
    return true;
}

bool captureFlightBackground(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image, const FlightCoverageAtlas& atlas) {
    if (atlas.plan.rectangles.empty()) {
        return true;
    }
    auto* pass = SDL_BeginGPUCopyPass(commands);
    if (!pass) {
        return false;
    }
    for (const auto& rectangle : atlas.plan.rectangles) {
        const auto& original = rectangle.drawable;
        const SDL_GPUTextureLocation from{image, 0, 0, original.leftPixels, original.topPixels, 0};
        const SDL_GPUTextureLocation to{
            atlas.background.get(), 0, 0, rectangle.atlas.leftPixels / scale, rectangle.atlas.topPixels / scale, 0};
        SDL_CopyGPUTextureToTexture(pass, &from, &to, original.widthPixels, original.heightPixels, 1, false);
    }
    SDL_EndGPUCopyPass(pass);
    return true;
}
} // namespace derivean::render
