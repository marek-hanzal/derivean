#pragma once

#include "render-graph/schema/RenderGraphCompilationResult.hpp"
#include "render-graph/schema/RenderGraphDefinition.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::renderGraph {

// Optional device capability callback allowing the compiler to verify unioned SDL_GPUTextureUsageFlags portability
// across Metal, Direct3D 12, and Vulkan before merging two logical textures onto one physical slot.
using TextureFormatUsageSupportChecker = bool (*)(void* userContext, SDL_GPUTextureFormat format,
                                                  SDL_GPUTextureUsageFlags usageFlags) noexcept;

// Deterministic Frostbite FrameGraph lifetime-interval transient aliasing compiler (O'Donnell GDC 2017;
// docs/credits.md):
//   1. Computes exact closed pass intervals [firstPassIndex, lastPassIndex] across all declared passes.
//   2. Assigns active non-overlapping transient textures and buffers onto shared physical slots using greedy interval
//      coloring ordered by descending byte footprint for maximum VRAM reduction.
//   3. Marks overwrite/discard barrier transitions whenever physical slot ownership transfers between passes.
//   4. Verifies strictly zero lifetime overlaps and exact logical-vs-physical byte accounting.
[[nodiscard]] RenderGraphCompilationResult compileRenderGraphTransientAliasing(
    const RenderGraphDefinition& definition, TextureFormatUsageSupportChecker formatUsageSupportChecker = nullptr,
    void* formatUsageSupportContext = nullptr);

} // namespace derivean::render::renderGraph
