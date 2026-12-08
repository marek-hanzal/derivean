#include "globe/fn/DrawOrbitalPlayerMarker.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "world/type/OrbitalPlayerMarkerUniforms.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <memory>

namespace derivean::render::world {

SDL_GPUGraphicsPipeline* acquireOrbitalPlayerMarkerPipeline(const device::GraphicsDevice& graphicsDevice) {
    const auto colorFormat = graphicsDevice.swapchainFormat();
    return graphicsDevice.acquireCachedGraphicsPipeline(
        "world/orbitalPlayerMarker",
        colorFormat,
        [&](SDL_GPUDevice* gpuDevice) -> SDL_GPUGraphicsPipeline* {
            const auto releaseShader = [gpuDevice](SDL_GPUShader* shader) { SDL_ReleaseGPUShader(gpuDevice, shader); };
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
                graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                    .resourcePath = "shader/world/OrbitalPlayerMarker.vert",
                    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                    .storageBufferCount = 3U,
                    .uniformBufferCount = 1U,
                }), releaseShader
            );
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
                graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                    .resourcePath = "shader/world/OrbitalPlayerMarker.frag",
                    .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                }), releaseShader
            );
            if (!vertexShader || !fragmentShader) {
                return nullptr;
            }

            SDL_GPUColorTargetDescription colorTarget{};
            colorTarget.format = colorFormat;
            colorTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
            colorTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
            colorTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
            colorTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;
            colorTarget.blend_state.enable_blend = true;

            SDL_GPUGraphicsPipelineCreateInfo pipeline{};
            pipeline.vertex_shader = vertexShader.get();
            pipeline.fragment_shader = fragmentShader.get();
            pipeline.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipeline.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
            pipeline.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
            pipeline.target_info.color_target_descriptions = &colorTarget;
            pipeline.target_info.num_color_targets = 1U;
            return SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipeline);
        }
    );
}

void drawOrbitalPlayerMarker(
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUGraphicsPipeline* pipeline,
    SDL_GPUTexture* colorTexture,
    const glm::uvec2& viewportSizePixels,
    const engine::world::SimulationWorldState& worldState,
    const simulation::GpuSimulationEngine& simulation,
    const engine::player::PlayerMapPose& playerPose,
    const glm::mat4& viewProjectionMatrix,
    const glm::vec3& cameraPosition,
    const glm::vec4& globeParameters,
    std::uint32_t subdivision,
    float displayPixelScale
) {
    const auto location = derivean::simulation::sphere::locateDelaunayBarycentric(
        worldState.planetGrid, playerPose.positionDirection
    );
    OrbitalPlayerMarkerUniforms uniforms{};
    uniforms.viewProjectionMatrix = viewProjectionMatrix;
    uniforms.playerDirectionAndDisplayScale = glm::vec4{
        static_cast<float>(playerPose.positionDirection.coordinateX),
        static_cast<float>(playerPose.positionDirection.coordinateY),
        static_cast<float>(playerPose.positionDirection.coordinateZ),
        displayPixelScale,
    };
    uniforms.playerHeading = glm::vec4{
        static_cast<float>(playerPose.headingDirection.coordinateX),
        static_cast<float>(playerPose.headingDirection.coordinateY),
        static_cast<float>(playerPose.headingDirection.coordinateZ),
        0.0f,
    };
    uniforms.radiusReferenceDepthAndReliefScale = globeParameters;
    uniforms.cameraPosition = glm::vec4{cameraPosition, 0.0f};
    uniforms.triangleFirstVertexAndSubdivision = glm::uvec4{location.triangleIndex * 3U, subdivision, 0U, 0U};
    uniforms.viewportSizeAndBoundsCount = glm::uvec4{viewportSizePixels, simulation.orbitalGlobeBoundsCount(), 0U};

    SDL_GPUColorTargetInfo target{};
    target.texture = colorTexture;
    target.load_op = SDL_GPU_LOADOP_LOAD;
    target.store_op = SDL_GPU_STOREOP_STORE;
    auto* renderPass = SDL_BeginGPURenderPass(commandBuffer, &target, 1U, nullptr);
    if (renderPass == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    SDL_GPUBuffer* planetBuffers[] = {
        simulation.planetGlobeVertexBuffer(), simulation.activePlanetCellStateBuffer(), simulation.orbitalGlobeBoundsBuffer(),
    };
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, planetBuffers, 3U);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_DrawGPUPrimitives(renderPass, 6U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(renderPass);
}

} // namespace derivean::render::world
