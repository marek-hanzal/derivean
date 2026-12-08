#include "world/service/WorldRenderer.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "voxel/constant/VoxelConstants.hpp"
#include "surface/visibility/fn/RecordSurfaceQuadDrawFinalization.hpp"
#include "surface/visibility/type/SurfaceCullUniforms.hpp"
#include "surface/visibility/constant/SurfaceQuadCapacity.hpp"
#include <glm/geometric.hpp>
#include <cmath>

namespace derivean::render::world {

namespace {

std::array<glm::vec4, 6> extractZeroToOneFrustumPlanes(const glm::mat4& viewProjectionMatrix) noexcept {
    const glm::vec4 row0{
        viewProjectionMatrix[0][0], viewProjectionMatrix[1][0], viewProjectionMatrix[2][0], viewProjectionMatrix[3][0]
    };
    const glm::vec4 row1{
        viewProjectionMatrix[0][1], viewProjectionMatrix[1][1], viewProjectionMatrix[2][1], viewProjectionMatrix[3][1]
    };
    const glm::vec4 row2{
        viewProjectionMatrix[0][2], viewProjectionMatrix[1][2], viewProjectionMatrix[2][2], viewProjectionMatrix[3][2]
    };
    const glm::vec4 row3{
        viewProjectionMatrix[0][3], viewProjectionMatrix[1][3], viewProjectionMatrix[2][3], viewProjectionMatrix[3][3]
    };

    std::array<glm::vec4, 6> planes = {
        row3 + row0, // Left
        row3 - row0, // Right
        row3 + row1, // Bottom
        row3 - row1, // Top
        row3 - row2, // Upper depth (Reversed-Z near plane, index 4 in SurfaceEmitVisibleQuads)
        row2,        // Lower depth (z >= 0)
    };
    for (glm::vec4& plane : planes) {
        const float normalLength = glm::length(glm::vec3{plane.x, plane.y, plane.z});
        if (normalLength > 1.0e-6f) {
            plane /= normalLength;
        }
    }
    return planes;
}

} // namespace

bool WorldRenderer::emitSurfaceQuads(
    SDL_GPUCommandBuffer* commandBuffer,
    const simulation::GpuSimulationEngine& gpuSimulationEngine,
    const engine::world::SimulationWorldState& worldState,
    SDL_GPUBuffer* materialTableBuffer,
    const glm::uvec4& rigidSurfaceMaterialSlots,
    const glm::vec3& residentSurfaceCameraPositionMeters,
    const glm::mat4& drawViewProjectionMatrix,
    const glm::vec4& shadowLightDirectionAndMode,
    std::uint32_t domainCount
) const {
    SDL_GPUStorageBufferReadWriteBinding outputBindings[3] = {
        SDL_GPUStorageBufferReadWriteBinding{visibleQuadsBuffer_, false},
        SDL_GPUStorageBufferReadWriteBinding{indirectDrawCommandBuffer_, false},
        SDL_GPUStorageBufferReadWriteBinding{cameraSubmergenceBuffer_, false},
    };
    SDL_GPUComputePass* cullPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, outputBindings, 3U);
    if (cullPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(cullPass, surfaceEmitQuadsPipeline_);
    SDL_GPUBuffer* cullReadBuffers[4] = {
        gpuSimulationEngine.activeSurfaceCellStateBuffer(),
        horizonSeamPatchBuffer_,
        gpuSimulationEngine.activePlanetCellStateBuffer(),
        materialTableBuffer,
    };
    SDL_BindGPUComputeStorageBuffers(cullPass, 0U, cullReadBuffers, 4U);
    SurfaceCullUniforms cullUniforms{};
    cullUniforms.frustumPlanes = extractZeroToOneFrustumPlanes(drawViewProjectionMatrix);
    cullUniforms.domainSpacingsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainSpacingMeters[0],
        engine::gpu::gpuSurfaceDomainSpacingMeters[1],
        engine::gpu::gpuSurfaceDomainSpacingMeters[2],
        engine::gpu::gpuSurfaceDomainSpacingMeters[3],
    };
    cullUniforms.domainReferenceDepthsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[2],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[3],
    };
    cullUniforms.domainQuantizationMeters = glm::vec4{
        static_cast<float>(engine::voxel::surfaceLayerStepMeters),
        0.0625f,
        0.125f,
        0.25f,
    };
    cullUniforms.domainSealDropsMeters = glm::vec4{2.0f, 8.0f, 32.0f, 128.0f};
    cullUniforms.domainRemainderEastMeters = gpuSimulationEngine.domainShiftRemainderEastMeters();
    cullUniforms.domainRemainderNorthMeters = gpuSimulationEngine.domainShiftRemainderNorthMeters();
    cullUniforms.cameraPositionAndPlanetRadius = glm::vec4{
        residentSurfaceCameraPositionMeters,
        static_cast<float>(worldState.planetConfiguration.planetRadiusMeters),
    };
    cullUniforms.rigidSurfaceMaterialSlots = rigidSurfaceMaterialSlots;
    cullUniforms.shadowLightDirectionAndMode = shadowLightDirectionAndMode;
    cullUniforms.maximumQuadCapacity = kMaximumVisibleQuadCapacity;
    cullUniforms.planetReferenceFluidDepthMeters =
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters);
    cullUniforms.horizonSeamTriangleCount = horizonSeamPatchCache_.triangleCount;
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cullUniforms, sizeof(cullUniforms));
    SDL_DispatchGPUCompute(cullPass, 64U, 64U, domainCount);
    SDL_EndGPUComputePass(cullPass);
    return recordSurfaceQuadDrawFinalization(
        commandBuffer, surfaceFinalizeQuadDrawPipeline_, indirectDrawCommandBuffer_, cullUniforms.maximumQuadCapacity
    );
}

} // namespace derivean::render::world
