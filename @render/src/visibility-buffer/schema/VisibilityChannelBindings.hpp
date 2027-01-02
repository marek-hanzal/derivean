#pragma once

#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::visibilityBuffer {

// Non-owning GPU buffer bindings for every hardware-rasterized opaque channel active in the current frame.
// Compute visibility resolve dispatches only channels whose bit is set in activeChannelMask.
struct VisibilityChannelBindings {
    std::uint32_t activeChannelMask = 0U;
    SDL_GPUBuffer* gpuTerrainMeshletVertexBuffer = nullptr;
    SDL_GPUBuffer* gpuTerrainMeshletQuantizationBoundsBuffer = nullptr;
    SDL_GPUBuffer* gpuTerrainMeshletIndexBuffer = nullptr;
    SDL_GPUBuffer* prismaticColumnVertexBuffer = nullptr;
    SDL_GPUBuffer* prismaticColumnIndexBuffer = nullptr;
    SDL_GPUBuffer* prismaticColumnInstanceBuffer = nullptr;
    SDL_GPUBuffer* columnContextClipmapBuffer = nullptr;
    SDL_GPUBuffer* stackRecipesBuffer = nullptr;
    SDL_GPUBuffer* stratigraphyRecordsBuffer = nullptr;
    const terrain::sparseSdf::SparseSdfGridUniforms* sparseSdfGridUniforms = nullptr;
    terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings liveMesoTilePoolBindings{};
    SDL_GPUBuffer* opaqueFluidVertexBuffer = nullptr;
    SDL_GPUBuffer* opaqueFluidIndexBuffer = nullptr;
    SDL_GPUBuffer* dynamicVoxelRecordBuffer = nullptr;
    SDL_GPUBuffer* dynamicVoxelVertexBuffer = nullptr;
    SDL_GPUBuffer* dynamicVoxelIndexBuffer = nullptr;
};

} // namespace derivean::render::visibilityBuffer
