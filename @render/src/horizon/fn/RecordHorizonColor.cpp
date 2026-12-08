#include "world/service/WorldRenderer.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "world/type/WorldFragmentUniforms.hpp"
#include "globe/type/GlobeVertexUniforms.hpp"
#include "world/type/WorldRenderView.hpp"
#include "surface/color/fn/BuildSurfaceGrainUniforms.hpp"
#include "surface/color/fn/ExtendLocalColorDepthRange.hpp"
#include "horizon/constant/HorizonTiers.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include <glm/common.hpp>

namespace derivean::render::world {

void WorldRenderer::recordHorizonColor(
    SDL_GPUCommandBuffer* commandBuffer,
    const simulation::GpuSimulationEngine& gpuSimulationEngine,
    const engine::world::SimulationWorldState& worldState,
    SDL_GPURenderPass* renderPass,
    SDL_GPUBuffer* materialTableBuffer,
    const WorldRenderView& view,
    const WorldFragmentUniforms& fragmentUniforms
) const {
    // Render the 1:1 authoritative dual Delaunay planet sphere (25 deg 16x near ground, 55 deg 4x mid-altitude,
    // full 360 deg 1x planet globe from orbital space) so flying from ground to space is 100% seamless (#107, #108).
    if (orbitalGlobePipeline_ != nullptr && horizonGlobeVertexBuffer_ != nullptr && horizonGlobeVertexCount_ > 0U) {
        const float clipHalfSpanMeters =
            view.drawLocalSurfaceDomains ? static_cast<float>(engine::gpu::gpuSurfaceHorizonClipHalfExtentMeters) : 0.0f;
        const float horizonRadialBiasMeters = view.drawLocalSurfaceDomains ? -0.5f : 0.0f;
        const std::uint32_t subdivMultiplier =
            (view.targetHorizonTier == 0U) ? 16U : ((view.targetHorizonTier == 1U) ? 4U : 1U);
        const glm::vec4 remEast = gpuSimulationEngine.domainShiftRemainderEastMeters();
        const glm::vec4 remNorth = gpuSimulationEngine.domainShiftRemainderNorthMeters();
        const float primaryThermoMaterialIndex = static_cast<float>(
            derivean::simulation::material::computeGpuMaterialTableIndex(
                worldState.currentPlanetState.primaryFluidMaterial
            )
        );

        WorldFragmentUniforms horizonFragmentUniforms = fragmentUniforms;
        horizonFragmentUniforms.viewFlags = glm::vec4{0.0f, 1.0f, clipHalfSpanMeters, fragmentUniforms.viewFlags.w};
        horizonFragmentUniforms.horizonClipCenterAndPlanetRadius = glm::vec4{
            -remEast.w - static_cast<float>(view.surfaceFrame.pendingSurfaceShiftEastMeters),
            -remNorth.w - static_cast<float>(view.surfaceFrame.pendingSurfaceShiftNorthMeters),
            static_cast<float>(worldState.planetConfiguration.planetRadiusMeters),
            0.0f,
        };
        if (view.surfaceFrame.hasPendingSurfaceShift) {
            horizonFragmentUniforms.surfaceGrain = buildSurfaceGrainUniforms(
                worldState.surfaceAnchor.grainOriginEastMeters, worldState.surfaceAnchor.grainOriginNorthMeters
            );
        }
        horizonFragmentUniforms.cameraPositionAndExposure = glm::vec4{view.cameraPositionMeters, fragmentUniforms.cameraPositionAndExposure.w};
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &horizonFragmentUniforms, sizeof(horizonFragmentUniforms));

        SDL_BindGPUGraphicsPipeline(renderPass, orbitalGlobePipeline_);

        GlobeVertexUniforms horizonGlobeUniforms{};
        horizonGlobeUniforms.viewProjectionMatrix = extendLocalColorDepthRange(view.viewProjectionMatrix);
        horizonGlobeUniforms.globeParameters = glm::vec4{
            engine::globe::orbitalGlobeRenderRadius,
            static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters),
            1.0f,
            primaryThermoMaterialIndex,
        };
        horizonGlobeUniforms.surfaceAnchorUpAndRadius = glm::vec4{
            static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateX),
            static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateY),
            static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateZ),
            static_cast<float>(worldState.planetConfiguration.planetRadiusMeters),
        };

        // 1. High-density N=48 near-field collar (<=0.13 m chord sagitta) seamlessly meeting Domain 3 (#108).
        if (view.targetHorizonTier == 0U && nearHorizonGlobeVertexBuffer_ != nullptr && nearHorizonGlobeVertexCount_ > 0U &&
            materialTableBuffer != nullptr && gpuSimulationEngine.activePlanetMantleLayerBuffer() != nullptr) {
            SDL_GPUBuffer* nearBuffers[4] = {
                nearHorizonGlobeVertexBuffer_,
                gpuSimulationEngine.activePlanetCellStateBuffer(),
                materialTableBuffer,
                gpuSimulationEngine.activePlanetMantleLayerBuffer(),
            };
            SDL_BindGPUVertexStorageBuffers(renderPass, 0U, nearBuffers, 4U);
            horizonGlobeUniforms.surfaceAnchorEastAndMode = glm::vec4{
                static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateX),
                static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateY),
                static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateZ),
                static_cast<float>(kNearHorizonSubdivisionMultiplier),
            };
            horizonGlobeUniforms.surfaceAnchorNorthAndBias = glm::vec4{
                static_cast<float>(worldState.surfaceAnchor.northAxis.coordinateX),
                static_cast<float>(worldState.surfaceAnchor.northAxis.coordinateY),
                static_cast<float>(worldState.surfaceAnchor.northAxis.coordinateZ),
                view.drawLocalSurfaceDomains ? -0.05f : 0.0f,
            };
            SDL_PushGPUVertexUniformData(commandBuffer, 0U, &horizonGlobeUniforms, sizeof(horizonGlobeUniforms));
            SDL_DrawGPUPrimitives(renderPass, nearHorizonGlobeVertexCount_ * kNearHorizonSubdivisionMultiplier, 1U, 0U, 0U);
        }

        // 2. Outer adaptive horizon cap (N=4 for Tier 0, N=2 for Tier 1, N=1 full sphere for Tier 2).
        if (materialTableBuffer != nullptr && gpuSimulationEngine.activePlanetMantleLayerBuffer() != nullptr) {
            SDL_GPUBuffer* vertexStorageBuffers[4] = {
                horizonGlobeVertexBuffer_,
                gpuSimulationEngine.activePlanetCellStateBuffer(),
                materialTableBuffer,
                gpuSimulationEngine.activePlanetMantleLayerBuffer(),
            };
            SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexStorageBuffers, 4U);
            horizonGlobeUniforms.surfaceAnchorEastAndMode = glm::vec4{
                static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateX),
                static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateY),
                static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateZ),
                static_cast<float>(subdivMultiplier),
            };
            horizonGlobeUniforms.surfaceAnchorNorthAndBias = glm::vec4{
                static_cast<float>(worldState.surfaceAnchor.northAxis.coordinateX),
                static_cast<float>(worldState.surfaceAnchor.northAxis.coordinateY),
                static_cast<float>(worldState.surfaceAnchor.northAxis.coordinateZ),
                horizonRadialBiasMeters,
            };
            if (view.targetHorizonTier == 1U) {
                horizonGlobeUniforms.flatMapScale.w = glm::smoothstep(
                    kHorizonParentBlendStartAltitudeMeters, kHorizonCoarseAltitudeMeters, view.cameraAltitudeMeters
                );
            }
            SDL_PushGPUVertexUniformData(commandBuffer, 0U, &horizonGlobeUniforms, sizeof(horizonGlobeUniforms));
            SDL_DrawGPUPrimitives(renderPass, horizonGlobeVertexCount_ * subdivMultiplier, 1U, 0U, 0U);
        }
    }
}

} // namespace derivean::render::world
