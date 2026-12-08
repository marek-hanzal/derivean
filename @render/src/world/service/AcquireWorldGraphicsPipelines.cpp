#include "world/service/WorldRenderer.hpp"
#include "globe/fn/DrawOrbitalPlayerMarker.hpp"

namespace derivean::render::world {

namespace {

SDL_GPUGraphicsPipeline* acquireSurfaceShadowPipeline(
    const device::GraphicsDevice& graphicsDevice,
    const char* pipelineName,
    const char* vertexShaderPath,
    std::uint32_t vertexStorageBufferCount
) {
    return graphicsDevice.acquireCachedGraphicsPipeline(
        pipelineName,
        SDL_GPU_TEXTUREFORMAT_D32_FLOAT,
        [&graphicsDevice, vertexShaderPath, vertexStorageBufferCount](SDL_GPUDevice* device) -> SDL_GPUGraphicsPipeline* {
            SDL_GPUShader* shadowVertexShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                .resourcePath = vertexShaderPath,
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                .samplerCount = 0U,
                .storageBufferCount = vertexStorageBufferCount,
                .uniformBufferCount = 1U,
            });
            SDL_GPUShader* shadowFragmentShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                .resourcePath = "shader/world/SurfaceShadowGpu.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = 0U,
                .storageBufferCount = 0U,
                .uniformBufferCount = 0U,
            });
            SDL_GPUGraphicsPipeline* pipeline = nullptr;
            if (shadowVertexShader != nullptr && shadowFragmentShader != nullptr) {
                SDL_GPUGraphicsPipelineCreateInfo shadowPipelineInfo{};
                shadowPipelineInfo.vertex_shader = shadowVertexShader;
                shadowPipelineInfo.fragment_shader = shadowFragmentShader;
                shadowPipelineInfo.vertex_input_state.num_vertex_buffers = 0U;
                shadowPipelineInfo.vertex_input_state.num_vertex_attributes = 0U;
                shadowPipelineInfo.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
                shadowPipelineInfo.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
                shadowPipelineInfo.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
                shadowPipelineInfo.rasterizer_state.depth_bias_constant_factor = 1.5f;
                shadowPipelineInfo.rasterizer_state.depth_bias_slope_factor = 2.0f;
                shadowPipelineInfo.rasterizer_state.enable_depth_bias = true;
                shadowPipelineInfo.depth_stencil_state.enable_depth_test = true;
                shadowPipelineInfo.depth_stencil_state.enable_depth_write = true;
                shadowPipelineInfo.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_LESS;
                shadowPipelineInfo.target_info.num_color_targets = 0U;
                shadowPipelineInfo.target_info.has_depth_stencil_target = true;
                shadowPipelineInfo.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
                pipeline = SDL_CreateGPUGraphicsPipeline(device, &shadowPipelineInfo);
            }
            if (shadowVertexShader != nullptr) SDL_ReleaseGPUShader(device, shadowVertexShader);
            if (shadowFragmentShader != nullptr) SDL_ReleaseGPUShader(device, shadowFragmentShader);
            return pipeline;
        }
    );
}

SDL_GPUGraphicsPipeline* createVertexPullingPipeline(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUShader* vertexShader,
    SDL_GPUShader* fragmentShader,
    SDL_GPUTextureFormat swapchainFormat,
    SDL_GPUCullMode cullMode = SDL_GPU_CULLMODE_BACK
) {
    SDL_GPUColorTargetDescription colorTargetDescription{};
    colorTargetDescription.format = swapchainFormat;

    SDL_GPUGraphicsPipelineCreateInfo pipelineInfo{};
    pipelineInfo.vertex_shader = vertexShader;
    pipelineInfo.fragment_shader = fragmentShader;
    pipelineInfo.vertex_input_state.num_vertex_buffers = 0U;
    pipelineInfo.vertex_input_state.num_vertex_attributes = 0U;
    pipelineInfo.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pipelineInfo.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    pipelineInfo.rasterizer_state.cull_mode = cullMode;
    pipelineInfo.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
    // Near water geometry relies on depth clamping (see the SDL rasterizer state in rendering credits).
    pipelineInfo.rasterizer_state.enable_depth_clip = false;
    pipelineInfo.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER_OR_EQUAL; // Reversed-Z
    pipelineInfo.depth_stencil_state.enable_depth_test = true;
    pipelineInfo.depth_stencil_state.enable_depth_write = true;
    pipelineInfo.target_info.color_target_descriptions = &colorTargetDescription;
    pipelineInfo.target_info.num_color_targets = 1U;
    pipelineInfo.target_info.has_depth_stencil_target = true;
    pipelineInfo.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    return SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipelineInfo);
}

} // namespace

void WorldRenderer::acquireWorldGraphicsPipelines(
    const device::GraphicsDevice& graphicsDevice
) {
    const SDL_GPUTextureFormat colorFormat = graphicsDevice.swapchainFormat();
    orbitalGlobePipeline_ = graphicsDevice.acquireCachedGraphicsPipeline(
        "world/orbitalGlobe",
        colorFormat,
        [&](SDL_GPUDevice* device) -> SDL_GPUGraphicsPipeline* {
            SDL_GPUShader* vertexShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                .resourcePath = "shader/world/PlanetGlobeGpu.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                .samplerCount = 0U,
                .storageBufferCount = 4U,
                .uniformBufferCount = 1U,
            });
            SDL_GPUShader* fragmentShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                .resourcePath = "shader/world/ContinuumSurface.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = kShadowCascadeCount,
                .storageBufferCount = 2U,
                .uniformBufferCount = 3U,
            });
            SDL_GPUGraphicsPipeline* pipeline = (vertexShader != nullptr && fragmentShader != nullptr)
                ? createVertexPullingPipeline(device, vertexShader, fragmentShader, colorFormat, SDL_GPU_CULLMODE_BACK)
                : nullptr;
            if (vertexShader != nullptr) SDL_ReleaseGPUShader(device, vertexShader);
            if (fragmentShader != nullptr) SDL_ReleaseGPUShader(device, fragmentShader);
            return pipeline;
        }
    );
    orbitalPlayerMarkerPipeline_ = acquireOrbitalPlayerMarkerPipeline(graphicsDevice);
    surfaceColumnsPipeline_ = graphicsDevice.acquireCachedGraphicsPipeline(
        "world/surfaceColumns",
        colorFormat,
        [&](SDL_GPUDevice* device) -> SDL_GPUGraphicsPipeline* {
            SDL_GPUShader* vertexShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                .resourcePath = "shader/world/SurfaceColumnGpu.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                .samplerCount = 0U,
                .storageBufferCount = 1U,
                .uniformBufferCount = 1U,
            });
            SDL_GPUShader* fragmentShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                .resourcePath = "shader/world/ContinuumSurface.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = kShadowCascadeCount,
                .storageBufferCount = 2U,
                .uniformBufferCount = 3U,
            });
            // Disable backface culling on local surface domains so intentional diving beneath liquid
            // waves renders physical Snell-window / submerged-fluid undersides instead of sky/starfield void (#127).
            SDL_GPUGraphicsPipeline* pipeline = (vertexShader != nullptr && fragmentShader != nullptr)
                ? createVertexPullingPipeline(device, vertexShader, fragmentShader, colorFormat, SDL_GPU_CULLMODE_NONE)
                : nullptr;
            if (vertexShader != nullptr) SDL_ReleaseGPUShader(device, vertexShader);
            if (fragmentShader != nullptr) SDL_ReleaseGPUShader(device, fragmentShader);
            return pipeline;
        }
    );
    surfaceShadowPipeline_ = acquireSurfaceShadowPipeline(
        graphicsDevice, "world/surfaceShadow", "shader/world/SurfaceShadowGpu.vert", 3U
    );
    surfaceQuadShadowPipeline_ = acquireSurfaceShadowPipeline(
        graphicsDevice, "world/surfaceQuadShadow", "shader/world/SurfaceQuadShadow.vert", 1U
    );
    skyDomePipeline_ = graphicsDevice.acquireCachedGraphicsPipeline(
        "world/skyDome",
        colorFormat,
        [&](SDL_GPUDevice* device) -> SDL_GPUGraphicsPipeline* {
            SDL_GPUShader* skyVertexShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                .resourcePath = "shader/world/SkyDome.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                .samplerCount = 0U,
                .storageBufferCount = 0U,
                .uniformBufferCount = 1U,
            });
            SDL_GPUShader* skyFragmentShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                .resourcePath = "shader/world/SkyDome.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = 0U,
                .storageBufferCount = 2U,
                .uniformBufferCount = 1U,
            });
            SDL_GPUGraphicsPipeline* pipeline = nullptr;
            if (skyVertexShader != nullptr && skyFragmentShader != nullptr) {
                SDL_GPUColorTargetDescription colorTargetDescription{};
                colorTargetDescription.format = colorFormat;

                SDL_GPUGraphicsPipelineCreateInfo skyPipelineInfo{};
                skyPipelineInfo.vertex_shader = skyVertexShader;
                skyPipelineInfo.fragment_shader = skyFragmentShader;
                skyPipelineInfo.vertex_input_state.num_vertex_buffers = 0U;
                skyPipelineInfo.vertex_input_state.num_vertex_attributes = 0U;
                skyPipelineInfo.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
                skyPipelineInfo.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
                skyPipelineInfo.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
                skyPipelineInfo.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
                skyPipelineInfo.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER_OR_EQUAL; // Reversed-Z far z = 0.0
                skyPipelineInfo.depth_stencil_state.enable_depth_test = true;
                skyPipelineInfo.depth_stencil_state.enable_depth_write = false;
                skyPipelineInfo.target_info.color_target_descriptions = &colorTargetDescription;
                skyPipelineInfo.target_info.num_color_targets = 1U;
                skyPipelineInfo.target_info.has_depth_stencil_target = true;
                skyPipelineInfo.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
                pipeline = SDL_CreateGPUGraphicsPipeline(device, &skyPipelineInfo);
            }
            if (skyVertexShader != nullptr) SDL_ReleaseGPUShader(device, skyVertexShader);
            if (skyFragmentShader != nullptr) SDL_ReleaseGPUShader(device, skyFragmentShader);
            return pipeline;
        }
    );
}

} // namespace derivean::render::world
