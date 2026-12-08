#include "surface/fn/DispatchSurfaceProbe.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "horizon/fn/ComputePlanetarySurfaceReliefEnvelope.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "horizon/fn/RecordHorizonSeamPatch.hpp"
#include "readback/type/SurfaceProbeUniforms.hpp"
#include <array>
#include <glm/geometric.hpp>
#include <optional>

namespace derivean::render::simulation {

bool dispatchSurfaceRaymarchProbe(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit
) noexcept {
    const auto seamTriangleCount = horizon::recordHorizonSeamPatch(
        resources.probeHorizonSeamPatchCache, resources.gpuDevice, commandBuffer, nullptr,
        resources.probeHorizonSeamPatchBuffer, resources.probeHorizonSeamPatchUploadBuffer,
        worldState.planetGrid, worldState.surfaceAnchor
    );
    if (!seamTriangleCount) {
        return false;
    }

    SDL_GPUStorageBufferReadWriteBinding probeBinding{resources.probeOutputBuffer, true};
    SDL_GPUComputePass* probePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &probeBinding, 1U);
    if (probePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(probePass, resources.surfaceProbePipeline);
    SDL_GPUBuffer* inputBuffers[4] = {
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
        resources.probeHorizonSeamPatchBuffer,
        resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
        resources.materialTableBuffer,
    };
    SDL_BindGPUComputeStorageBuffers(probePass, 0U, inputBuffers, 4U);

    float seamCountBits = 0.0f;
    std::memcpy(&seamCountBits, &*seamTriangleCount, sizeof(seamCountBits));

    const auto reliefEnvelope = engine::world::computePlanetarySurfaceReliefEnvelope(worldState);
    const float derivedProbeMaxDistanceMeters = engine::gpu::computeDerivedGpuSurfaceProbeMaxDistanceMeters(
        static_cast<double>(cameraRayOriginMeters.y),
        static_cast<double>(cameraRayOriginMeters.x),
        static_cast<double>(-cameraRayOriginMeters.z),
        reliefEnvelope.minSurfaceElevationMeters,
        worldState.planetConfiguration.planetRadiusMeters
    );

    SurfaceProbeUniforms probeUniforms{};
    probeUniforms.rayOriginMeters = glm::vec4{
        cameraRayOriginMeters,
        static_cast<float>(worldState.planetConfiguration.planetRadiusMeters),
    };
    probeUniforms.rayDirectionUnit =
        glm::vec4{cameraRayDirectionUnit, derivedProbeMaxDistanceMeters};
    probeUniforms.domainSpacingsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainSpacingMeters[0],
        engine::gpu::gpuSurfaceDomainSpacingMeters[1],
        engine::gpu::gpuSurfaceDomainSpacingMeters[2],
        engine::gpu::gpuSurfaceDomainSpacingMeters[3],
    };
    probeUniforms.domainReferenceDepthsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[2],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[3],
    };
    probeUniforms.playerPositionAndPadding = glm::vec4{
        worldState.cameraState.surfacePositionMeters.x,
        -worldState.cameraState.surfacePositionMeters.z,
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters),
        seamCountBits,
    };
    probeUniforms.domainRemainderEastMeters = glm::vec4{
        static_cast<float>(resources.domainShiftRemainderEastMeters[0]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[1]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[2]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[3]),
    };
    probeUniforms.domainRemainderNorthMeters = glm::vec4{
        static_cast<float>(resources.domainShiftRemainderNorthMeters[0]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[1]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[2]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[3]),
    };
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &probeUniforms, sizeof(probeUniforms));
    SDL_DispatchGPUCompute(probePass, 1U, 4U, 1U);
    SDL_EndGPUComputePass(probePass);
    return true;
}

} // namespace derivean::render::simulation
