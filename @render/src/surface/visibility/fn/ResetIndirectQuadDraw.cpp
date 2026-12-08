#include "world/service/WorldRenderer.hpp"
#include "surface/visibility/type/SurfaceQuadDrawCommand.hpp"

namespace derivean::render::world {

void WorldRenderer::resetIndirectQuadDraw(
    SDL_GPUCopyPass* copyPass
) const {
    const SDL_GPUTransferBufferLocation source{indirectResetTransferBuffer_, 0U};
    const SDL_GPUBufferRegion destination{indirectDrawCommandBuffer_, 0U, sizeof(SurfaceQuadDrawCommand)};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
}

} // namespace derivean::render::world
