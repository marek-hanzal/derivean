#include "voxel-render/fn/VoxelPipeline.hpp"
#include "voxel-render/schema/VoxelFaceInstance.hpp"
#include <cstddef>

namespace derivean::render {
namespace {
constexpr SDL_GPUVertexBufferDescription layout{0, sizeof(VoxelFaceInstance), SDL_GPU_VERTEXINPUTRATE_INSTANCE, 0};
constexpr SDL_GPUVertexAttribute attributes[]{
    {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(VoxelFaceInstance, lowerCornerMeters)},
    {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_UINT, offsetof(VoxelFaceInstance, faceAndMaterial)}};
constexpr SDL_GPUVertexInputState faces{&layout, 1, attributes, 2};
constexpr SDL_GPUVertexBufferDescription pageLayout{0, sizeof(std::uint32_t), SDL_GPU_VERTEXINPUTRATE_INSTANCE, 0};
constexpr SDL_GPUVertexAttribute pageAttribute{0, 0, SDL_GPU_VERTEXELEMENTFORMAT_UINT, 0};
constexpr SDL_GPUVertexInputState pageFaces{&pageLayout, 1, &pageAttribute, 1};
constexpr device::ShaderLoadSpecification flightVertex{"shader/voxel-render/FlightVoxel.vert",
                                                       SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1};
constexpr device::ShaderLoadSpecification pageVertex{"shader/voxel-render/FlightPage.vert", SDL_GPU_SHADERSTAGE_VERTEX,
                                                     0, 0, 1};
} // namespace

SDL_GPUGraphicsPipeline* createVoxelPipeline(const device::GraphicsDevice& graphics, DepthOrder order) {
    if (order == DepthOrder::nearAtOne) {
        return createOpaquePipeline(graphics, flightVertex,
                                    {"shader/voxel-render/FlightVoxel.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 1},
                                    faces, order);
    }
    return createOpaquePipeline(
        graphics, {"shader/voxel-render/VoxelTerrain.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
        {"shader/voxel-render/VoxelTerrain.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 1}, faces);
}

SDL_GPUGraphicsPipeline* createFlightVoxelPipeline(const device::GraphicsDevice& graphics, bool packed) {
    // The nearest opposite physical crossing is already in D32. A tie leaves it intact.
    return createOpaquePipeline(
        graphics, packed ? pageVertex : flightVertex,
        {"shader/voxel-render/CompositeFlightVoxel.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 2, 0, 2},
        packed ? pageFaces : faces, DepthOrder::strictNearAtOne, OpaqueOutput::nativeColor);
}
} // namespace derivean::render
