#include "voxel-render/fn/VoxelPipeline.hpp"
#include "voxel-render/schema/VoxelFaceInstance.hpp"
#include <cstddef>

namespace derivean::render {
SDL_GPUGraphicsPipeline* createVoxelPipeline(const device::GraphicsDevice& graphics, DepthOrder order, bool composite) {
    const SDL_GPUVertexBufferDescription layout{0, sizeof(VoxelFaceInstance), SDL_GPU_VERTEXINPUTRATE_INSTANCE, 0};
    const SDL_GPUVertexAttribute attributes[]{
        {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(VoxelFaceInstance, lowerCornerMeters)},
        {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_UINT, offsetof(VoxelFaceInstance, faceAndMaterial)}};
    // The clipping plane can start inside matter. Keep the two-sided boundary used by the Jolt picking ray.
    if (composite) {
        return createOpaquePipeline(
            graphics, {"shader/voxel-render/FlightVoxel.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
            {"shader/voxel-render/CompositeFlightVoxel.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 4, 0, 2},
            {&layout, 1, attributes, 2}, order);
    }
    if (order == DepthOrder::nearAtOne) {
        return createOpaquePipeline(graphics,
                                    {"shader/voxel-render/FlightVoxel.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
                                    {"shader/voxel-render/FlightVoxel.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 1},
                                    {&layout, 1, attributes, 2}, order);
    }
    return createOpaquePipeline(
        graphics, {"shader/voxel-render/VoxelTerrain.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
        {"shader/voxel-render/VoxelTerrain.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 1}, {&layout, 1, attributes, 2});
}

SDL_GPUGraphicsPipeline* createPagePipeline(const device::GraphicsDevice& graphics) {
    const SDL_GPUVertexBufferDescription layout{0, sizeof(std::uint32_t), SDL_GPU_VERTEXINPUTRATE_INSTANCE, 0};
    const SDL_GPUVertexAttribute attribute{0, 0, SDL_GPU_VERTEXELEMENTFORMAT_UINT, 0};
    return createOpaquePipeline(
        graphics, {"shader/voxel-render/FlightPage.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
        {"shader/voxel-render/CompositeFlightVoxel.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 4, 0, 2},
        {&layout, 1, &attribute, 1}, DepthOrder::nearAtOne);
}
} // namespace derivean::render
