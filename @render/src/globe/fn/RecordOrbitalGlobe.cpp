#include "world/service/WorldRenderer.hpp"
#include "globe/constant/OrbitalGlobeGeometry.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "globe/type/GlobeVertexUniforms.hpp"
#include <glm/geometric.hpp>

namespace derivean::render::world {

bool WorldRenderer::recordOrbitalGlobe(
    SDL_GPUCommandBuffer* commandBuffer,
    const simulation::GpuSimulationEngine& gpuSimulationEngine,
    const engine::world::SimulationWorldState& worldState,
    SDL_GPURenderPass* renderPass,
    SDL_GPUBuffer* materialTableBuffer,
    const glm::mat4& viewProjectionMatrix,
    const glm::vec4& orbitalGlobeParameters
) const {
    if (orbitalGlobePipeline_ != nullptr && gpuSimulationEngine.planetGlobeVertexCount() > 0U &&
        materialTableBuffer != nullptr && gpuSimulationEngine.activePlanetMantleLayerBuffer() != nullptr) {
        SDL_BindGPUGraphicsPipeline(renderPass, orbitalGlobePipeline_);
        SDL_GPUBuffer* vertexStorageBuffers[4] = {
            gpuSimulationEngine.planetGlobeVertexBuffer(),
            gpuSimulationEngine.activePlanetCellStateBuffer(),
            materialTableBuffer,
            gpuSimulationEngine.activePlanetMantleLayerBuffer(),
        };
        SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexStorageBuffers, 4U);

        const auto& interiorConfiguration = worldState.planetConfiguration.interiorConfiguration;
        const double upperMantleReferenceTemperatureKelvin =
            derivean::simulation::interior::computeUpperMantleInitialReferenceTemperatureKelvin(
                interiorConfiguration
            );

        GlobeVertexUniforms globeUniforms{};
        globeUniforms.viewProjectionMatrix = viewProjectionMatrix;
        globeUniforms.globeParameters = orbitalGlobeParameters;
        globeUniforms.surfaceAnchorUpAndRadius = glm::vec4{
            0.0f,
            1.0f,
            0.0f,
            static_cast<float>(worldState.planetConfiguration.planetRadiusMeters),
        };
        globeUniforms.diagnosticOverlayParameters = glm::vec4{
            static_cast<float>(static_cast<std::uint32_t>(worldState.cameraState.orbitalDiagnosticOverlayMode)),
            static_cast<float>(interiorConfiguration.initialMantlePotentialTemperatureKelvin),
            static_cast<float>(upperMantleReferenceTemperatureKelvin),
            0.0f,
        };
        globeUniforms.diagnosticOverlayScaleLimits = glm::vec4{
            static_cast<float>(interiorConfiguration.maximumChemicalCrustThicknessMeters),
            static_cast<float>(interiorConfiguration.maximumLithosphereThicknessMeters),
            static_cast<float>(interiorConfiguration.felsicCrustReferenceDensityKilogramsPerCubicMeter),
            static_cast<float>(interiorConfiguration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter),
        };

        if (worldState.cameraState.orbitalFlatMapEnabled) {
            const glm::vec3 vpRow0{viewProjectionMatrix[0][0], viewProjectionMatrix[1][0], viewProjectionMatrix[2][0]};
            const glm::vec3 vpRow1{viewProjectionMatrix[0][1], viewProjectionMatrix[1][1], viewProjectionMatrix[2][1]};
            const float row0Len = glm::length(vpRow0);
            const float aspectRatio = (row0Len > 1.0e-5f) ? (glm::length(vpRow1) / row0Len) : 1.6f;
            const glm::vec2 flatScale = engine::globe::computeOrbitalFlatMapScale(
                aspectRatio,
                worldState.cameraState.orbitalFlatZoom
            );
            globeUniforms.flatMapScale = glm::vec4{flatScale.x, flatScale.y, 1.0f, 0.0f};
            constexpr float kTwoPi = 6.28318530717958647692f;
            constexpr std::array<float, 3> kStripOffsets = {-kTwoPi, 0.0f, kTwoPi};
            for (const float stripOffset : kStripOffsets) {
                globeUniforms.flatMapParams = glm::vec4{
                    1.0f,
                    worldState.cameraState.orbitalFlatCenterLonRadians,
                    worldState.cameraState.orbitalFlatCenterLatRadians,
                    stripOffset,
                };
                SDL_PushGPUVertexUniformData(commandBuffer, 0U, &globeUniforms, sizeof(globeUniforms));
                SDL_DrawGPUPrimitives(renderPass, gpuSimulationEngine.planetGlobeVertexCount(), 1U, 0U, 0U);
            }
        } else {
            const auto sphereVertexCount =
                static_cast<std::uint32_t>(worldState.planetGrid.triangles.size() * 3U);
            globeUniforms.flatMapParams = glm::vec4{0.0f, 0.0f, 0.0f, 0.0f};
            globeUniforms.flatMapScale = glm::vec4{1.0f, 1.0f, static_cast<float>(kOrbitalGlobeSubdivisionMultiplier), 0.0f};
            SDL_PushGPUVertexUniformData(commandBuffer, 0U, &globeUniforms, sizeof(globeUniforms));
            SDL_DrawGPUPrimitives(
                renderPass,
                sphereVertexCount * kOrbitalGlobeSubdivisionMultiplier,
                1U,
                0U,
                0U
            );
            return true;
        }
    }
    return false;
}

} // namespace derivean::render::world
