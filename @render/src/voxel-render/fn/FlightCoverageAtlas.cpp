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

std::shared_ptr<SDL_GPUTexture> attachment(SDL_GPUDevice* device, SDL_GPUTextureFormat format,
                                           SDL_GPUTextureUsageFlags usage, unsigned divisor = 1) {
    SDL_GPUTextureCreateInfo description{};
    description.type = SDL_GPU_TEXTURETYPE_2D;
    description.format = format;
    description.usage = usage;
    description.width = budget.atlasWidthPixels / divisor;
    description.height = budget.atlasHeightPixels / divisor;
    description.layer_count_or_depth = 1;
    description.num_levels = 1;
    description.sample_count = SDL_GPU_SAMPLECOUNT_1;
    return {SDL_CreateGPUTexture(device, &description), [device](SDL_GPUTexture* texture) {
                if (texture) {
                    SDL_ReleaseGPUTexture(device, texture);
                }
            }};
}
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
            atlas.format = previous->format;
            transfer.retainedBytes += bytes;
        }
    }
    atlas.plan = std::move(*plan);
    return true;
}

bool allocateFlightCoverageAtlas(FlightCoverageAtlas& atlas, SDL_GPUDevice* device, SDL_GPUTextureFormat format) {
    if (atlas.plan.rectangles.empty() || atlas.samples) {
        return true;
    }
    atlas.samples = attachment(device, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                               SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER);
    atlas.depth = attachment(device, SDL_GPU_TEXTUREFORMAT_D32_FLOAT, SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET);
    atlas.background = attachment(device, format, SDL_GPU_TEXTUREUSAGE_SAMPLER, scale);
    SDL_GPUSamplerCreateInfo sample{};
    sample.address_mode_u = sample.address_mode_v = sample.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    atlas.sampler = {SDL_CreateGPUSampler(device, &sample), [device](SDL_GPUSampler* sampler) {
                         if (sampler) {
                             SDL_ReleaseGPUSampler(device, sampler);
                         }
                     }};
    atlas.format = format;
    return atlas.samples && atlas.depth && atlas.background && atlas.sampler;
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
