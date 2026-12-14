#pragma once
#include "globe/schema/GlobeCache.hpp"
#include "opaque/fn/DrawOpaqueSurfaces.hpp"
#include <expected>
#include <string>

namespace derivean::engine::planetView {
struct Source;
struct Projection;
struct Scale;
} // namespace derivean::engine::planetView

namespace derivean::render {
// The HUD samples the same scale in display units as the cut.
[[nodiscard]] SDL_FColor sectionColor(const engine::planetView::Scale& scale, double value);

// The viewport is in drawable pixels and must have the projection's aspect ratio.
// Keep the result until the projection, selection, lighting or drawable layout changes.
[[nodiscard]] std::expected<OpaqueSurface, std::string> prepareGlobe(const engine::planetView::Source& source,
                                                                     const engine::planetView::Projection& projection,
                                                                     SDL_Rect viewport, bool daylight,
                                                                     float pixelDensity, GlobeCache& cache);

// After clearing the target and before the interface. Submission remains with the caller.
[[nodiscard]] inline bool drawGlobe(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands,
                                    SDL_GPUTexture* image, unsigned widthPixels, unsigned heightPixels,
                                    const OpaqueSurface& surface) {
    return drawOpaqueSurfaces(graphics, commands, image, widthPixels, heightPixels, {&surface, 1});
}
} // namespace derivean::render
