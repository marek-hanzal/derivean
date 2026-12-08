// Records the world render passes together so the globe, local surface, horizon, shadows and sky share the same camera and render targets (1377 lines).
#include "world/service/WorldRenderer.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildHorizonSeamPatch.hpp"
#include "gpu/type/GpuPlanetGlobeVertex.hpp"
#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "interior/fn/InteriorProperties.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "player/fn/ComputePlayerMapPose.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voxel/constant/VoxelConstants.hpp"
#include "world/constant/LocalSurfaceColorDepth.hpp"
#include "world/fn/AtmosphericOpticalDepth.hpp"
#include "world/fn/BuildSkyDomeUniforms.hpp"
#include "world/fn/BuildSurfaceGrainUniforms.hpp"
#include "world/fn/DrawOrbitalPlayerMarker.hpp"
#include "world/fn/EvaluateSkyLight.hpp"
#include "world/fn/RecordSurfaceQuadDrawFinalization.hpp"
#include "world/fn/ShadowCascadeBuilder.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/type/CameraSubmergenceState.hpp"
#include "world/type/GlobeVertexUniforms.hpp"
#include "world/type/SurfaceCullUniforms.hpp"
#include "world/type/SurfaceQuadDrawCommand.hpp"
#include "world/type/SurfaceVertexUniforms.hpp"
#include "world/type/WorldFragmentUniforms.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vector_relational.hpp>
#include <queue>
#include <unordered_set>
#include <utility>
#include <vector>

namespace derivean::render::world {

namespace {

constexpr float kOrbitalGlobeRadialReliefScale = 0.000032f;
constexpr std::uint32_t kOrbitalGlobeSubdivision = 2U;
constexpr std::uint32_t kOrbitalGlobeSubdivMultiplier = kOrbitalGlobeSubdivision * kOrbitalGlobeSubdivision;
constexpr std::uint32_t kMaximumVisibleQuadCapacity = 1500000U;
constexpr std::uint32_t kSurfaceRenderQuadByteSize = 64U;
constexpr std::uint32_t kMaxHorizonSeamTriangles = engine::gpu::kMaxHorizonSeamTriangles;
constexpr std::uint32_t kNearHorizonSubdivN = 48U;
constexpr std::uint32_t kNearHorizonSubdivMultiplier = kNearHorizonSubdivN * kNearHorizonSubdivN;
constexpr float kHorizonParentBlendStartAltitudeMeters = 350000.0f;
constexpr float kHorizonCoarseAltitudeMeters = 400000.0f;
using engine::gpu::GpuHorizonSeamTriangle;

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

// Gribb & Hartmann (2001) clip-space frustum planes for 0 <= depth <= w, in either depth order.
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

// Keep the screen rays and distant plane, with a 78 micrometre depth-clamp band for an 8 cm near plane.
glm::mat4 extendLocalColorDepthRange(glm::mat4 viewProjection) noexcept {
    // A constant homogeneous W identifies orthographic projections used by depth readback.
    if (viewProjection[0][3] == 0.0f && viewProjection[1][3] == 0.0f && viewProjection[2][3] == 0.0f) {
        return viewProjection;
    }
    for (glm::length_t column = 0; column < viewProjection.length(); ++column) {
        viewProjection[column][2] *= localSurfaceColorDepthScale;
    }
    return viewProjection;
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

WorldRenderer::~WorldRenderer() {
    shutdown();
}

bool WorldRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    gpuDevice_ = graphicsDevice.deviceHandle();
    if (gpuDevice_ == nullptr) {
        return false;
    }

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

    SDL_GPUTextureCreateInfo shadowTexInfo{};
    shadowTexInfo.type = SDL_GPU_TEXTURETYPE_2D;
    shadowTexInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    shadowTexInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    shadowTexInfo.width = kShadowCascadeResolution;
    shadowTexInfo.height = kShadowCascadeResolution;
    shadowTexInfo.layer_count_or_depth = 1U;
    shadowTexInfo.num_levels = 1U;
    shadowTexInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
    bool allShadowMapsCreated = true;
    for (SDL_GPUTexture*& shadowTex : shadowMapTextures_) {
        shadowTex = SDL_CreateGPUTexture(gpuDevice_, &shadowTexInfo);
        allShadowMapsCreated = allShadowMapsCreated && (shadowTex != nullptr);
    }

    SDL_GPUSamplerCreateInfo samplerInfo{};
    samplerInfo.min_filter = SDL_GPU_FILTER_NEAREST;
    samplerInfo.mag_filter = SDL_GPU_FILTER_NEAREST;
    samplerInfo.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerInfo.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInfo.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInfo.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    shadowNearestClampSampler_ = SDL_CreateGPUSampler(gpuDevice_, &samplerInfo);

    surfaceEmitQuadsPipeline_ = graphicsDevice.acquireCachedComputePipeline(surfaceQuadEmissionPipelineSpecification);
    surfaceFinalizeQuadDrawPipeline_ =
        graphicsDevice.acquireCachedComputePipeline(surfaceQuadFinalizationPipelineSpecification);

    SDL_GPUBufferCreateInfo visibleQuadsInfo{
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        kMaximumVisibleQuadCapacity * kSurfaceRenderQuadByteSize,
        0U,
    };
    SDL_GPUBufferCreateInfo indirectBufferInfo{
        SDL_GPU_BUFFERUSAGE_INDIRECT | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        static_cast<std::uint32_t>(sizeof(SurfaceQuadDrawCommand)),
        0U,
    };
    SDL_GPUTransferBufferCreateInfo resetTransferInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        static_cast<std::uint32_t>(sizeof(SurfaceQuadDrawCommand)),
        0U,
    };
    SDL_GPUBufferCreateInfo cameraSubmergenceBufferInfo{
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        static_cast<std::uint32_t>(sizeof(CameraSubmergenceState)),
        0U,
    };
    SDL_GPUTransferBufferCreateInfo cameraSubmergenceResetInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        static_cast<std::uint32_t>(sizeof(CameraSubmergenceState)),
        0U,
    };
    const std::uint32_t seamPatchBytes =
        kMaxHorizonSeamTriangles * static_cast<std::uint32_t>(sizeof(GpuHorizonSeamTriangle));
    SDL_GPUBufferCreateInfo seamPatchBufferInfo{
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        seamPatchBytes,
        0U,
    };
    SDL_GPUTransferBufferCreateInfo seamPatchTransferInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        seamPatchBytes,
        0U,
    };

    visibleQuadsBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &visibleQuadsInfo);
    indirectDrawCommandBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &indirectBufferInfo);
    indirectResetTransferBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &resetTransferInfo);
    cameraSubmergenceBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &cameraSubmergenceBufferInfo);
    cameraSubmergenceResetTransferBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &cameraSubmergenceResetInfo);
    horizonSeamPatchBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &seamPatchBufferInfo);
    horizonSeamPatchUploadBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &seamPatchTransferInfo);

    if (orbitalGlobePipeline_ == nullptr || orbitalPlayerMarkerPipeline_ == nullptr || surfaceColumnsPipeline_ == nullptr ||
        surfaceShadowPipeline_ == nullptr || surfaceQuadShadowPipeline_ == nullptr || skyDomePipeline_ == nullptr || !allShadowMapsCreated ||
        shadowNearestClampSampler_ == nullptr ||
        surfaceEmitQuadsPipeline_ == nullptr || surfaceFinalizeQuadDrawPipeline_ == nullptr || visibleQuadsBuffer_ == nullptr ||
        indirectDrawCommandBuffer_ == nullptr || indirectResetTransferBuffer_ == nullptr ||
        cameraSubmergenceBuffer_ == nullptr || cameraSubmergenceResetTransferBuffer_ == nullptr ||
        horizonSeamPatchBuffer_ == nullptr || horizonSeamPatchUploadBuffer_ == nullptr) {
        std::fprintf(stderr, "[render] Failed to initialize WorldRenderer GPU indirect pipelines: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    // The reset payload stays immutable across frames and both emission passes.
    void* mappedReset = SDL_MapGPUTransferBuffer(gpuDevice_, indirectResetTransferBuffer_, false);
    if (mappedReset == nullptr) {
        std::fprintf(stderr, "[render] Failed to map terrain draw reset: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    const SurfaceQuadDrawCommand resetCommand{};
    std::memcpy(mappedReset, &resetCommand, sizeof(resetCommand));
    SDL_UnmapGPUTransferBuffer(gpuDevice_, indirectResetTransferBuffer_);

    void* mappedSubmergenceReset = SDL_MapGPUTransferBuffer(gpuDevice_, cameraSubmergenceResetTransferBuffer_, false);
    if (mappedSubmergenceReset == nullptr) {
        std::fprintf(stderr, "[render] Failed to map camera submergence reset: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    const CameraSubmergenceState zeroSubmergenceState{};
    std::memcpy(mappedSubmergenceReset, &zeroSubmergenceState, sizeof(zeroSubmergenceState));
    SDL_UnmapGPUTransferBuffer(gpuDevice_, cameraSubmergenceResetTransferBuffer_);

    // Queue texture initialization independently so a cancelled first frame cannot discard the clears.
    SDL_GPUCommandBuffer* shadowInitialization = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    if (shadowInitialization == nullptr) {
        std::fprintf(stderr, "[render] Failed to acquire the shadow initialization command buffer: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    for (SDL_GPUTexture* shadowMap : shadowMapTextures_) {
        SDL_GPUDepthStencilTargetInfo clearTarget{};
        clearTarget.texture = shadowMap;
        clearTarget.clear_depth = 1.0f;
        clearTarget.load_op = SDL_GPU_LOADOP_CLEAR;
        clearTarget.store_op = SDL_GPU_STOREOP_STORE;
        SDL_GPURenderPass* clearPass = SDL_BeginGPURenderPass(shadowInitialization, nullptr, 0U, &clearTarget);
        if (clearPass == nullptr) {
            std::fprintf(stderr, "[render] Failed to record a shadow map clear: %s\n", SDL_GetError());
            SDL_CancelGPUCommandBuffer(shadowInitialization);
            shutdown();
            return false;
        }
        SDL_EndGPURenderPass(clearPass);
    }
    if (!SDL_SubmitGPUCommandBuffer(shadowInitialization)) {
        std::fprintf(stderr, "[render] Failed to submit the shadow map clears: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    return true;
}

void WorldRenderer::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    // Graphics and compute pipelines are owned by GraphicsDevice's pipeline cache.
    orbitalGlobePipeline_ = nullptr;
    orbitalPlayerMarkerPipeline_ = nullptr;
    surfaceColumnsPipeline_ = nullptr;
    surfaceShadowPipeline_ = nullptr;
    surfaceQuadShadowPipeline_ = nullptr;
    skyDomePipeline_ = nullptr;
    for (SDL_GPUTexture*& shadowTex : shadowMapTextures_) {
        if (shadowTex != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice_, shadowTex);
            shadowTex = nullptr;
        }
    }
    if (shadowNearestClampSampler_ != nullptr) {
        SDL_ReleaseGPUSampler(gpuDevice_, shadowNearestClampSampler_);
        shadowNearestClampSampler_ = nullptr;
    }
    surfaceEmitQuadsPipeline_ = nullptr;
    surfaceFinalizeQuadDrawPipeline_ = nullptr;
    if (visibleQuadsBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, visibleQuadsBuffer_);
        visibleQuadsBuffer_ = nullptr;
    }
    if (indirectDrawCommandBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, indirectDrawCommandBuffer_);
        indirectDrawCommandBuffer_ = nullptr;
    }
    if (indirectResetTransferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, indirectResetTransferBuffer_);
        indirectResetTransferBuffer_ = nullptr;
    }
    if (cameraSubmergenceBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, cameraSubmergenceBuffer_);
        cameraSubmergenceBuffer_ = nullptr;
    }
    if (cameraSubmergenceResetTransferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, cameraSubmergenceResetTransferBuffer_);
        cameraSubmergenceResetTransferBuffer_ = nullptr;
    }
    if (horizonGlobeVertexBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, horizonGlobeVertexBuffer_);
        horizonGlobeVertexBuffer_ = nullptr;
    }
    if (horizonGlobeUploadBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, horizonGlobeUploadBuffer_);
        horizonGlobeUploadBuffer_ = nullptr;
    }
    if (nearHorizonGlobeVertexBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, nearHorizonGlobeVertexBuffer_);
        nearHorizonGlobeVertexBuffer_ = nullptr;
    }
    if (nearHorizonGlobeUploadBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, nearHorizonGlobeUploadBuffer_);
        nearHorizonGlobeUploadBuffer_ = nullptr;
    }
    if (horizonSeamPatchBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, horizonSeamPatchBuffer_);
        horizonSeamPatchBuffer_ = nullptr;
    }
    if (horizonSeamPatchUploadBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, horizonSeamPatchUploadBuffer_);
        horizonSeamPatchUploadBuffer_ = nullptr;
    }
    horizonUploadCommandBuffer_ = nullptr;
    horizonGlobeVertexCapacity_ = 0U;
    horizonGlobeVertexCount_ = 0U;
    nearHorizonGlobeVertexCapacity_ = 0U;
    nearHorizonGlobeVertexCount_ = 0U;
    horizonSeamTriangleCount_ = 0U;
    cachedHorizonCapAnchor_ = glm::vec3{0.0f, 0.0f, 0.0f};
    cachedNearHorizonCapAnchor_ = glm::vec3{0.0f, 0.0f, 0.0f};
    cachedSeamPatchAnchorUp_ = glm::vec3{0.0f, 0.0f, 0.0f};
    cachedSeamPatchAnchorEast_ = glm::vec3{0.0f, 0.0f, 0.0f};
    cachedSeamPatchPlanetCellCount_ = 0U;
    cachedHorizonPlanetCellCount_ = 0U;
    cachedHorizonCapTier_ = UINT32_MAX;
    cachedHorizonFirstCellDirection_ = glm::vec3{0.0f, 0.0f, 0.0f};
    gpuDevice_ = nullptr;
}

void WorldRenderer::resolveHorizonSubmission(SDL_GPUCommandBuffer* commandBuffer, bool submitted) const noexcept {
    if (commandBuffer == nullptr || horizonUploadCommandBuffer_ != commandBuffer) {
        return;
    }
    horizonUploadCommandBuffer_ = nullptr;
    if (!submitted) {
        // A cancelled upload can leave the destination with bytes from the previous cap or anchor.
        horizonGlobeVertexCount_ = 0U;
        nearHorizonGlobeVertexCount_ = 0U;
        horizonSeamTriangleCount_ = 0U;
    }
}

bool WorldRenderer::drawWorld(
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUTexture* colorTargetTexture,
    SDL_GPUTexture* depthTargetTexture,
    const glm::uvec2& viewportSizePixels,
    const simulation::GpuSimulationEngine& gpuSimulationEngine,
    const engine::world::SimulationWorldState& worldState,
    const glm::mat4& viewProjectionMatrix,
    const glm::vec3& cameraPositionMeters,
    const glm::vec3& shadingDirectionUnit,
    float displayPixelScale
) const {
    orbitalGlobeDepthRecorded_ = false;
    if (commandBuffer == nullptr || colorTargetTexture == nullptr) {
        return false;
    }

    SDL_GPUColorTargetInfo colorTarget{};
    colorTarget.texture = colorTargetTexture;
    colorTarget.clear_color = {0.015f, 0.014f, 0.022f, 1.0f};
    colorTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    colorTarget.store_op = SDL_GPU_STOREOP_STORE;
    const auto clearColorTarget = [&] {
        // SDL submits an acquired swapchain target for presentation. Initialize its color even if
        // the depth attachment was unavailable so a HUD pass may safely load this background.
        SDL_GPURenderPass* clearPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, nullptr);
        if (clearPass == nullptr) {
            return false;
        }
        SDL_EndGPURenderPass(clearPass);
        return true;
    };
    if (depthTargetTexture == nullptr) {
        return clearColorTarget();
    }
    if (horizonUploadCommandBuffer_ != nullptr && horizonUploadCommandBuffer_ != commandBuffer) {
        resolveHorizonSubmission(horizonUploadCommandBuffer_, false);
    }

    const bool isOrbitalGlobe = (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe);

    // Adaptive 3-tier watertight dual Delaunay planet cap so flying from ground level to 30,000 km space
    // always renders the entire visible planetary sphere seamlessly without cutoff (#107, #108):
    // - Tier 0 (alt <= 60 km): 25 deg cap, 1-to-16 subdivision (~15 m chord sag)
    // - Tier 1 (60 km < alt <= 400 km): 55 deg cap, 1-to-4 subdivision
    // - Tier 2 (alt > 400 km, orbital space): full 360 deg planet sphere, 1-to-1 Delaunay (~245k verts)
    const float cameraAltitudeMeters = std::max(0.0f, cameraPositionMeters.y);
    const std::uint32_t targetHorizonTier =
        (cameraAltitudeMeters > kHorizonCoarseAltitudeMeters) ? 2U : ((cameraAltitudeMeters > 60000.0f) ? 1U : 0U);
    const float localDomainsMaxAltitudeMeters =
        static_cast<float>(engine::gpu::gpuSurfaceLocalDomainsMaxAltitudeMeters);
    SDL_GPUBuffer* materialTableBuffer = gpuSimulationEngine.materialTableBuffer();
    const glm::uvec4 rigidSurfaceMaterialSlots = gpuSimulationEngine.rigidSurfaceMaterialSlots();
    const bool drawLocalSurfaceDomains =
        cameraAltitudeMeters <= localDomainsMaxAltitudeMeters && materialTableBuffer != nullptr;

    // Unified coordinate transform for deferred surface-shift frames (#127 P2):
    // When moveSurfaceCameraAndReanchor advances worldState.surfaceAnchor and cameraPositionMeters
    // by (+shiftEast, +shiftNorth) before the GPU surface shift commits to VRAM, the resident GPU
    // surface buffer and domain shift remainders remain in the previous anchor frame where any
    // physical world point satisfies pResident = pAnchor + (+shiftEast, 0, -shiftNorth). Transforming
    // camera position, view-projection matrix, frustum planes, CSM shadow cascades, fragment shading,
    // and world-locked grain origin together guarantees rendered terrain geometry, shadows, grain,
    // and submergence optics share one authoritative frame while horizon globe stays in the new anchor.
    const bool hasPendingSurfaceShift =
        !isOrbitalGlobe &&
        (std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
         std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6);
    const double pendingSurfaceShiftEastMeters =
        hasPendingSurfaceShift ? worldState.pendingGpuShiftEastMeters : 0.0;
    const double pendingSurfaceShiftNorthMeters =
        hasPendingSurfaceShift ? worldState.pendingGpuShiftNorthMeters : 0.0;
    const glm::vec3 residentSurfaceCameraPositionMeters = hasPendingSurfaceShift
        ? (cameraPositionMeters +
           glm::vec3{
               static_cast<float>(pendingSurfaceShiftEastMeters),
               0.0f,
               static_cast<float>(-pendingSurfaceShiftNorthMeters),
           })
        : cameraPositionMeters;
    glm::mat4 residentSurfaceViewProjectionMatrix = viewProjectionMatrix;
    if (hasPendingSurfaceShift) {
        // Right-multiplying column-major VP by T(-shiftEast, 0, +shiftNorth) modifies only column 3
        // (8 FP64 FMAs instead of a full 64-FMA matrix product).
        const glm::dvec4 translatedColumn3 =
            glm::dvec4(viewProjectionMatrix[3]) +
            glm::dvec4(viewProjectionMatrix[0]) * (-pendingSurfaceShiftEastMeters) +
            glm::dvec4(viewProjectionMatrix[2]) * pendingSurfaceShiftNorthMeters;
        residentSurfaceViewProjectionMatrix[3] = glm::vec4(translatedColumn3);
    }
    const double residentGrainOriginEastMeters =
        worldState.surfaceAnchor.grainOriginEastMeters - pendingSurfaceShiftEastMeters;
    const double residentGrainOriginNorthMeters =
        worldState.surfaceAnchor.grainOriginNorthMeters - pendingSurfaceShiftNorthMeters;

    const auto resetIndirectQuadDraw = [&](SDL_GPUCopyPass* copyPass) {
        const SDL_GPUTransferBufferLocation source{indirectResetTransferBuffer_, 0U};
        const SDL_GPUBufferRegion destination{indirectDrawCommandBuffer_, 0U, sizeof(SurfaceQuadDrawCommand)};
        SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
    };

    // Initialize the indirect draw before either the light-facing or the camera-facing quad pass.
    if (!isOrbitalGlobe && surfaceEmitQuadsPipeline_ != nullptr) {
        SDL_GPUCopyPass* resetPass = SDL_BeginGPUCopyPass(commandBuffer);
        if (resetPass == nullptr) {
            return clearColorTarget();
        }
        resetIndirectQuadDraw(resetPass);
        SDL_GPUTransferBufferLocation submergenceResetSource{cameraSubmergenceResetTransferBuffer_, 0U};
        SDL_GPUBufferRegion submergenceResetDestination{
            cameraSubmergenceBuffer_, 0U, static_cast<std::uint32_t>(sizeof(CameraSubmergenceState))
        };
        SDL_UploadToGPUBuffer(resetPass, &submergenceResetSource, &submergenceResetDestination, false);

        const auto& planetGrid = worldState.planetGrid;
        if (planetGrid.totalCellCount > 0U && !planetGrid.cellDirections.empty() && !planetGrid.triangles.empty()) {
            const glm::vec3 anchorUp{
                static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateX),
                static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateY),
                static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateZ),
            };
            const glm::vec3 firstCellDir{
                static_cast<float>(planetGrid.cellDirections[0].coordinateX),
                static_cast<float>(planetGrid.cellDirections[0].coordinateY),
                static_cast<float>(planetGrid.cellDirections[0].coordinateZ),
            };
            const bool planetGridChanged =
                (cachedHorizonPlanetCellCount_ != planetGrid.totalCellCount) ||
                (glm::length(firstCellDir - cachedHorizonFirstCellDirection_) > 1.0e-5f);
            const bool anchorDriftedForTier =
                (targetHorizonTier == 0U && glm::dot(anchorUp, cachedHorizonCapAnchor_) < 0.985f) ||
                (targetHorizonTier == 1U && glm::dot(anchorUp, cachedHorizonCapAnchor_) < 0.940f);
            const bool needsHorizonCapRebuild =
                (horizonGlobeVertexCount_ == 0U) ||
                (cachedHorizonCapTier_ != targetHorizonTier) ||
                planetGridChanged ||
                anchorDriftedForTier;
            const bool needsNearCollarRebuild =
                (targetHorizonTier == 0U) &&
                ((nearHorizonGlobeVertexCount_ == 0U) ||
                 planetGridChanged ||
                 (cachedHorizonCapTier_ != targetHorizonTier) ||
                 (glm::dot(anchorUp, cachedNearHorizonCapAnchor_) < 0.99990f));

            const auto uploadVertexList = [&](
                const std::vector<engine::gpu::GpuPlanetGlobeVertex>& verts,
                SDL_GPUBuffer*& dstBuf,
                SDL_GPUTransferBuffer*& xferBuf,
                std::uint32_t& capacity,
                std::uint32_t& count
            ) {
                const std::uint32_t needed = static_cast<std::uint32_t>(verts.size());
                if (needed > capacity) {
                    if (dstBuf != nullptr) {
                        SDL_ReleaseGPUBuffer(gpuDevice_, dstBuf);
                        dstBuf = nullptr;
                    }
                    if (xferBuf != nullptr) {
                        SDL_ReleaseGPUTransferBuffer(gpuDevice_, xferBuf);
                        xferBuf = nullptr;
                    }
                    const std::uint32_t newCap = std::max(needed, 4096U);
                    const std::uint32_t bytes =
                        newCap * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetGlobeVertex));
                    SDL_GPUBufferCreateInfo bufInfo{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, bytes, 0U};
                    SDL_GPUTransferBufferCreateInfo xferInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, bytes, 0U};
                    dstBuf = SDL_CreateGPUBuffer(gpuDevice_, &bufInfo);
                    xferBuf = SDL_CreateGPUTransferBuffer(gpuDevice_, &xferInfo);
                    capacity = (dstBuf != nullptr && xferBuf != nullptr) ? newCap : 0U;
                }
                count = 0U;
                if (needed > 0U && needed <= capacity) {
                    const std::uint32_t bytes =
                        needed * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetGlobeVertex));
                    if (void* mapped = SDL_MapGPUTransferBuffer(gpuDevice_, xferBuf, true)) {
                        std::memcpy(mapped, verts.data(), bytes);
                        SDL_UnmapGPUTransferBuffer(gpuDevice_, xferBuf);
                        SDL_GPUTransferBufferLocation src{xferBuf, 0U};
                        SDL_GPUBufferRegion dst{dstBuf, 0U, bytes};
                        SDL_UploadToGPUBuffer(resetPass, &src, &dst, false);
                        horizonUploadCommandBuffer_ = commandBuffer;
                        count = needed;
                    }
                }
            };

            if (needsHorizonCapRebuild || needsNearCollarRebuild) {
                const double capCosineThreshold =
                    (planetGrid.totalCellCount <= 2048U || targetHorizonTier == 2U)
                        ? -1.1
                        : ((targetHorizonTier == 1U) ? 0.573 : 0.906);
                const double nearCollarCosine = (planetGrid.totalCellCount <= 2048U) ? 0.90 : 0.9985;
                std::vector<engine::gpu::GpuPlanetGlobeVertex> capVertices;
                std::vector<engine::gpu::GpuPlanetGlobeVertex> nearCollarVertices;
                if (needsHorizonCapRebuild) {
                    capVertices.reserve((targetHorizonTier == 2U) ? (planetGrid.triangles.size() * 3U) : 16384U);
                }
                if (needsNearCollarRebuild) {
                    nearCollarVertices.reserve(512U);
                }
                for (const auto& triangle : planetGrid.triangles) {
                    std::uint32_t i0 = triangle.vertexIndices[0];
                    std::uint32_t i1 = triangle.vertexIndices[1];
                    std::uint32_t i2 = triangle.vertexIndices[2];
                    const auto& d0 = planetGrid.cellDirections[i0];
                    const auto& d1 = planetGrid.cellDirections[i1];
                    const auto& d2 = planetGrid.cellDirections[i2];
                    const double dot0 = derivean::simulation::math::computeDotProduct(d0, worldState.surfaceAnchor.upAxis);
                    const double dot1 = derivean::simulation::math::computeDotProduct(d1, worldState.surfaceAnchor.upAxis);
                    const double dot2 = derivean::simulation::math::computeDotProduct(d2, worldState.surfaceAnchor.upAxis);
                    const double maxDot = std::max(dot0, std::max(dot1, dot2));
                    const bool inOuterCap = needsHorizonCapRebuild && (capCosineThreshold <= -1.0 || maxDot >= capCosineThreshold);
                    const bool inNearCollar = needsNearCollarRebuild && (maxDot >= nearCollarCosine);
                    if (!inOuterCap && !inNearCollar) {
                        continue;
                    }
                    const auto edge1 = derivean::simulation::math::subtractVectors(d1, d0);
                    const auto edge2 = derivean::simulation::math::subtractVectors(d2, d0);
                    if (derivean::simulation::math::computeDotProduct(
                            derivean::simulation::math::computeCrossProduct(edge1, edge2), d0) < 0.0) {
                        std::swap(i1, i2);
                    }
                    const std::array<std::uint32_t, 3> orderedIndices{i0, i1, i2};
                    for (const std::uint32_t cellIndex : orderedIndices) {
                        const auto& dir = planetGrid.cellDirections[cellIndex];
                        const engine::gpu::GpuPlanetGlobeVertex v{
                            .directionX = static_cast<float>(dir.coordinateX),
                            .directionY = static_cast<float>(dir.coordinateY),
                            .directionZ = static_cast<float>(dir.coordinateZ),
                            .cellIndex = cellIndex,
                        };
                        if (inOuterCap) {
                            capVertices.push_back(v);
                        }
                        if (inNearCollar) {
                            nearCollarVertices.push_back(v);
                        }
                    }
                }
                if (needsHorizonCapRebuild) {
                    uploadVertexList(
                        capVertices, horizonGlobeVertexBuffer_, horizonGlobeUploadBuffer_,
                        horizonGlobeVertexCapacity_, horizonGlobeVertexCount_
                    );
                    if (horizonGlobeVertexCount_ > 0U) {
                        cachedHorizonCapAnchor_ = anchorUp;
                        cachedHorizonPlanetCellCount_ = planetGrid.totalCellCount;
                        cachedHorizonCapTier_ = targetHorizonTier;
                        cachedHorizonFirstCellDirection_ = firstCellDir;
                    }
                }
                if (needsNearCollarRebuild) {
                    uploadVertexList(
                        nearCollarVertices, nearHorizonGlobeVertexBuffer_, nearHorizonGlobeUploadBuffer_,
                        nearHorizonGlobeVertexCapacity_, nearHorizonGlobeVertexCount_
                    );
                    if (nearHorizonGlobeVertexCount_ > 0U) {
                        cachedNearHorizonCapAnchor_ = anchorUp;
                    }
                }
            }

            // The local mesh and shadow casters sample the seam in the coordinate frame of the GPU cells.
            // A queued shift has already advanced the camera's anchor, but the resident cells still use the old basis.
            const auto& seamPatchAnchor = hasPendingSurfaceShift
                ? gpuSimulationEngine.residentSurfaceAnchor()
                : worldState.surfaceAnchor;
            const glm::vec3 seamPatchUp{
                static_cast<float>(seamPatchAnchor.upAxis.coordinateX),
                static_cast<float>(seamPatchAnchor.upAxis.coordinateY),
                static_cast<float>(seamPatchAnchor.upAxis.coordinateZ),
            };
            const glm::vec3 seamPatchEast{
                static_cast<float>(seamPatchAnchor.eastAxis.coordinateX),
                static_cast<float>(seamPatchAnchor.eastAxis.coordinateY),
                static_cast<float>(seamPatchAnchor.eastAxis.coordinateZ),
            };
            const bool needsSeamPatchRebuild =
                drawLocalSurfaceDomains &&
                ((horizonSeamTriangleCount_ == 0U) ||
                 (cachedSeamPatchPlanetCellCount_ != planetGrid.totalCellCount) ||
                 (glm::length(seamPatchUp - cachedSeamPatchAnchorUp_) > 1.0e-7f) ||
                 (glm::length(seamPatchEast - cachedSeamPatchAnchorEast_) > 1.0e-7f));
            if (needsSeamPatchRebuild && horizonSeamPatchBuffer_ != nullptr && horizonSeamPatchUploadBuffer_ != nullptr) {
                horizonSeamTriangleCount_ = 0U;
                std::array<GpuHorizonSeamTriangle, kMaxHorizonSeamTriangles> seamTriangles{};
                const std::uint32_t seamCount =
                    engine::gpu::buildHorizonSeamPatchTriangles(planetGrid, seamPatchAnchor, seamTriangles);
                if (seamCount > 0U) {
                    const std::uint32_t bytes =
                        seamCount * static_cast<std::uint32_t>(sizeof(GpuHorizonSeamTriangle));
                    if (void* mapped = SDL_MapGPUTransferBuffer(gpuDevice_, horizonSeamPatchUploadBuffer_, true)) {
                        std::memcpy(mapped, seamTriangles.data(), bytes);
                        SDL_UnmapGPUTransferBuffer(gpuDevice_, horizonSeamPatchUploadBuffer_);
                        SDL_GPUTransferBufferLocation src{horizonSeamPatchUploadBuffer_, 0U};
                        SDL_GPUBufferRegion dst{horizonSeamPatchBuffer_, 0U, bytes};
                        SDL_UploadToGPUBuffer(resetPass, &src, &dst, false);
                        horizonUploadCommandBuffer_ = commandBuffer;
                        horizonSeamTriangleCount_ = seamCount;
                        cachedSeamPatchAnchorUp_ = seamPatchUp;
                        cachedSeamPatchAnchorEast_ = seamPatchEast;
                        cachedSeamPatchPlanetCellCount_ = planetGrid.totalCellCount;
                    }
                }
            }
        }
        SDL_EndGPUCopyPass(resetPass);

    }

    const auto emitSurfaceQuads = [&](
        const glm::mat4& drawViewProjectionMatrix,
        const glm::vec4& shadowLightDirectionAndMode,
        std::uint32_t domainCount
    ) {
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
        cullUniforms.horizonSeamTriangleCount = horizonSeamTriangleCount_;
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cullUniforms, sizeof(cullUniforms));
        SDL_DispatchGPUCompute(cullPass, 64U, 64U, domainCount);
        SDL_EndGPUComputePass(cullPass);
        return recordSurfaceQuadDrawFinalization(
            commandBuffer, surfaceFinalizeQuadDrawPipeline_, indirectDrawCommandBuffer_, cullUniforms.maximumQuadCapacity
        );
    };

    // Evaluate unified pressure-gated and irradiance-coupled atmospheric lighting once per frame so CSM shadows,
    // local surface shading, orbital globe shading, and sky dome rendering share one authoritative astronomy
    // and optical-depth contract (#126).
    const auto astronomyState = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
        worldState.planetConfiguration.astronomyConfiguration,
        engine::world::readWorldSimulationClock(worldState)
    );
    const double solarIrradianceScale =
        computeAuthoritativeSolarIrradianceScale(astronomyState.solarConstantWattsPerSquareMeter);
    const double surfaceAtmosphericPressurePascals =
        worldState.currentPlanetState.surfaceAtmosphericPressurePascals;
    const float surfaceAtmosphericOpticalDepthScale = static_cast<float>(
        computeSurfaceAtmosphericOpticalDepthScale(surfaceAtmosphericPressurePascals)
    );
    const SkyLightingState skyLight = evaluateSkyLighting(
        shadingDirectionUnit,
        surfaceAtmosphericPressurePascals,
        solarIrradianceScale
    );

    // The terrain shader uses cascade visibility only for direct sunlight.
    const bool hasDirectSunlight = glm::any(glm::greaterThan(skyLight.sunDirect, glm::vec3{0.0f}));
    ShadowCascadeDrawPlan shadowPlan{};
    if (!isOrbitalGlobe && drawLocalSurfaceDomains && surfaceShadowPipeline_ != nullptr && hasDirectSunlight) {
        shadowPlan = buildShadowCascadeDrawPlan(
            residentSurfaceCameraPositionMeters,
            skyLight.sunDirectionEnu,
            residentGrainOriginEastMeters,
            residentGrainOriginNorthMeters,
            gpuSimulationEngine.domainShiftRemainderEastMeters(),
            gpuSimulationEngine.domainShiftRemainderNorthMeters(),
            static_cast<float>(worldState.planetConfiguration.planetRadiusMeters),
            static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters),
            horizonSeamTriangleCount_
        );
    }

    // Culling the rendered D0 and D1 surfaces from the light preserves their cliffs and shared seam.
    constexpr std::uint32_t nearestCascadeDomainCount = 2U;
    if (shadowPlan.shadowsActive && !emitSurfaceQuads(
            shadowPlan.fragmentUniforms.lightViewProjectionMatrices[0],
            glm::vec4{skyLight.sunDirectionEnu, 1.0f},
            nearestCascadeDomainCount
        )) {
        return clearColorTarget();
    }

    if (shadowPlan.shadowsActive && surfaceShadowPipeline_ != nullptr) {
        SDL_GPUBuffer* shadowVertexBuffers[3] = {
            gpuSimulationEngine.activeSurfaceCellStateBuffer(),
            horizonSeamPatchBuffer_,
            gpuSimulationEngine.activePlanetCellStateBuffer(),
        };
        for (std::uint32_t cascadeIndex = 0U; cascadeIndex < kShadowCascadeCount; ++cascadeIndex) {
            SDL_GPUDepthStencilTargetInfo shadowDepthTarget{};
            shadowDepthTarget.texture = shadowMapTextures_[cascadeIndex];
            shadowDepthTarget.clear_depth = 1.0f;
            shadowDepthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
            shadowDepthTarget.store_op = SDL_GPU_STOREOP_STORE;

            SDL_GPURenderPass* shadowPass = SDL_BeginGPURenderPass(commandBuffer, nullptr, 0U, &shadowDepthTarget);
            if (shadowPass == nullptr) {
                return clearColorTarget();
            }
            if (cascadeIndex == 0U) {
                const SurfaceVertexUniforms surfaceUniforms{
                    .viewProjectionMatrix = shadowPlan.fragmentUniforms.lightViewProjectionMatrices[cascadeIndex],
                    .maximumQuadCapacity = kMaximumVisibleQuadCapacity,
                };
                SDL_BindGPUGraphicsPipeline(shadowPass, surfaceQuadShadowPipeline_);
                SDL_BindGPUVertexStorageBuffers(shadowPass, 0U, &visibleQuadsBuffer_, 1U);
                SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
                SDL_DrawGPUPrimitivesIndirect(shadowPass, indirectDrawCommandBuffer_, 0U, 1U);
            } else {
                SDL_BindGPUGraphicsPipeline(shadowPass, surfaceShadowPipeline_);
                SDL_BindGPUVertexStorageBuffers(shadowPass, 0U, shadowVertexBuffers, 3U);
                for (std::uint32_t drawIndex = 0U; drawIndex < shadowPlan.cascadeDrawCounts[cascadeIndex]; ++drawIndex) {
                    const auto& drawCommand = shadowPlan.cascadeDraws[cascadeIndex][drawIndex];
                    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &drawCommand.uniforms, sizeof(drawCommand.uniforms));
                    SDL_DrawGPUPrimitives(shadowPass, drawCommand.vertexCount, 1U, 0U, 0U);
                }
            }
            SDL_EndGPURenderPass(shadowPass);
        }
    }

    if (!isOrbitalGlobe && drawLocalSurfaceDomains && surfaceEmitQuadsPipeline_ != nullptr) {
        if (shadowPlan.shadowsActive) {
            // The light pass has consumed its quads. Reuse the same buffers for the visible mesh.
            SDL_GPUCopyPass* resetPass = SDL_BeginGPUCopyPass(commandBuffer);
            if (resetPass == nullptr) {
                return clearColorTarget();
            }
            resetIndirectQuadDraw(resetPass);
            SDL_EndGPUCopyPass(resetPass);
        }
        if (!emitSurfaceQuads(
                residentSurfaceViewProjectionMatrix, glm::vec4{0.0f}, engine::gpu::gpuSurfaceDomainCount
            )) {
            return clearColorTarget();
        }
    }

    SDL_GPUDepthStencilTargetInfo depthTarget{};
    depthTarget.texture = depthTargetTexture;
    depthTarget.clear_depth = 0.0f; // Reversed-Z far plane
    depthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    depthTarget.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, &depthTarget);
    if (renderPass == nullptr) {
        return clearColorTarget();
    }

    const float spaceBlendT = std::clamp((cameraAltitudeMeters - localDomainsMaxAltitudeMeters) / 80000.0f, 0.0f, 1.0f);
    const float spaceBlendSmooth = spaceBlendT * spaceBlendT * (3.0f - 2.0f * spaceBlendT);
    const float atmosphericWeight = isOrbitalGlobe ? 0.0f : (1.0f - spaceBlendSmooth);
    // Use the observer's planet-relative zenith in both camera coordinate frames. This preserves
    // day/night adaptation across flight and orbit while giving every pixel the same exposure.
    const glm::vec3 observerPositionFromPlanetCenter = isOrbitalGlobe
        ? cameraPositionMeters
        : cameraPositionMeters + glm::vec3{0.0f, static_cast<float>(worldState.planetConfiguration.planetRadiusMeters), 0.0f};
    const float observerSunElevationSine = glm::dot(observerPositionFromPlanetCenter, shadingDirectionUnit) /
        std::max(glm::length(observerPositionFromPlanetCenter), 1.0e-6f);
    const bool usesCartographicLighting = isOrbitalGlobe &&
        (worldState.cameraState.orbitalFlatMapEnabled || worldState.cameraState.orbitalUnlitEnabled);
    constexpr float neutralCameraExposure = 0.94f;
    constexpr float nightCameraExposure = 1.48f;
    const float nightAdaptation = (solarIrradianceScale > 0.0 && !usesCartographicLighting)
        ? 1.0f - glm::smoothstep(-0.08f, 0.20f, observerSunElevationSine)
        : 0.0f;
    const float cameraExposure = std::lerp(neutralCameraExposure, nightCameraExposure, nightAdaptation);

    const bool shouldDrawSkyDome =
        (skyDomePipeline_ != nullptr) &&
        !(isOrbitalGlobe && worldState.cameraState.orbitalFlatMapEnabled);
    // A visible water underside uses the same atmospheric and solar radiance as the fullscreen sky.
    SkyDomeUniforms skyDomeUniforms{};
    if (shouldDrawSkyDome) {
        skyDomeUniforms = buildSkyDomeUniforms(
            worldState, viewProjectionMatrix, cameraPositionMeters, shadingDirectionUnit, cameraExposure, isOrbitalGlobe
        );
        skyDomeUniforms.skyAmbientIrradiance = glm::vec4{skyLight.skyAmbient, 0.0f};
        skyDomeUniforms.sunDirectIrradiance = glm::vec4{skyLight.sunDirect, 0.0f};
        skyDomeUniforms.submergedSunDirection = glm::vec4{skyLight.sunDirectionEnu, 0.0f};
    }
    SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &skyDomeUniforms, sizeof(skyDomeUniforms));

    WorldFragmentUniforms fragmentUniforms{};
    fragmentUniforms.viewFlags = glm::vec4{isOrbitalGlobe ? 1.0f : 0.0f, 0.0f, 0.0f, atmosphericWeight};
    fragmentUniforms.shadingDirection = glm::vec4{
        isOrbitalGlobe ? shadingDirectionUnit : skyLight.sunDirectionEnu,
        skyLight.sunElevationSine,
    };
    if (!isOrbitalGlobe) {
        fragmentUniforms.surfaceGrain = buildSurfaceGrainUniforms(residentGrainOriginEastMeters, residentGrainOriginNorthMeters);
    }
    fragmentUniforms.cameraPositionAndExposure = glm::vec4{residentSurfaceCameraPositionMeters, cameraExposure};
    fragmentUniforms.sunDirectRadiance = glm::vec4{skyLight.sunDirect, surfaceAtmosphericOpticalDepthScale};
    fragmentUniforms.skyAmbientRadiance = glm::vec4{skyLight.skyAmbient, 0.0f};
    fragmentUniforms.skySideRadiance = glm::vec4{skyLight.skySide, 0.0f};
    fragmentUniforms.skyAntiRadiance = glm::vec4{skyLight.skyAnti, 0.0f};
    fragmentUniforms.groundBounceRadiance = glm::vec4{skyLight.groundBounce, static_cast<float>(solarIrradianceScale)};
    const float markerDisplayScale = displayPixelScale > 0.0f ? displayPixelScale : 1.0f;
    fragmentUniforms.orbitalDisplayFlags = glm::vec4{
        worldState.cameraState.orbitalUnlitEnabled ? 1.0f : 0.0f, markerDisplayScale, 0.0f, 0.0f,
    };
    engine::player::PlayerMapPose playerMapPose{};
    if (isOrbitalGlobe) {
        playerMapPose = engine::player::computePlayerMapPose(worldState);
        if (worldState.cameraState.orbitalFlatMapEnabled) {
            const auto& position = playerMapPose.positionDirection;
            const auto& heading = playerMapPose.headingDirection;
            const double cosineLatitude = std::hypot(position.coordinateX, position.coordinateZ);
            const bool atPole = cosineLatitude <= 1.0e-7;
            const double latitude = std::atan2(position.coordinateY, atPole ? 0.0 : cosineLatitude);
            if (atPole) {
                // At a pole the tangent heading selects the meridian along which the player will leave.
                fragmentUniforms.orbitalPlayerFlatPose = glm::vec4{
                    static_cast<float>(std::atan2(-heading.coordinateZ, heading.coordinateX)),
                    static_cast<float>(latitude), 0.0f, position.coordinateY > 0.0 ? -1.0f : 1.0f,
                };
            } else {
                const double longitude = std::atan2(-position.coordinateZ, position.coordinateX);
                const derivean::simulation::math::Vector3Double east{-std::sin(longitude), 0.0, -std::cos(longitude)};
                const auto north = derivean::simulation::math::computeCrossProduct(position, east);
                // Common cos(latitude) scale preserves the bearing as longitude stretches toward the pole.
                fragmentUniforms.orbitalPlayerFlatPose = glm::vec4{
                    static_cast<float>(longitude),
                    static_cast<float>(latitude),
                    static_cast<float>(derivean::simulation::math::computeDotProduct(heading, east)),
                    static_cast<float>(cosineLatitude * derivean::simulation::math::computeDotProduct(heading, north)),
                };
            }
        }
    }
    fragmentUniforms.orbitalFlatParams = glm::vec4{
        worldState.cameraState.orbitalFlatMapEnabled ? 1.0f : 0.0f,
        worldState.cameraState.orbitalFlatCenterLonRadians,
        worldState.cameraState.orbitalFlatCenterLatRadians,
        worldState.cameraState.orbitalFlatZoom,
    };
    fragmentUniforms.orbitalDiagnosticParameters = glm::vec4{
        isOrbitalGlobe
            ? static_cast<float>(static_cast<std::uint32_t>(worldState.cameraState.orbitalDiagnosticOverlayMode))
            : 0.0f,
        0.0f,
        0.0f,
        0.0f,
    };
    if (isOrbitalGlobe &&
        worldState.cameraState.orbitalDiagnosticOverlayMode == engine::camera::OrbitalDiagnosticOverlayMode::CrustAge) {
        constexpr double secondsPerJulianYear = 365.25 * 86400.0;
        const double ageScaleYears = std::max(
            1.0,
            std::max(worldState.elapsedSimulationSeconds, worldState.latestPlanetDiagnostics.maximumCrustAgeSeconds) /
                secondsPerJulianYear
        );
        fragmentUniforms.orbitalDiagnosticParameters.y = static_cast<float>(1.0 / std::log1p(ageScaleYears));
    }
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &fragmentUniforms, sizeof(fragmentUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &shadowPlan.fragmentUniforms, sizeof(shadowPlan.fragmentUniforms));

    std::array<SDL_GPUTextureSamplerBinding, kShadowCascadeCount> shadowSamplerBindings{};
    for (std::uint32_t c = 0U; c < kShadowCascadeCount; ++c) {
        shadowSamplerBindings[c] = SDL_GPUTextureSamplerBinding{shadowMapTextures_[c], shadowNearestClampSampler_};
    }
    SDL_BindGPUFragmentSamplers(renderPass, 0U, shadowSamplerBindings.data(), kShadowCascadeCount);

    if (materialTableBuffer != nullptr && cameraSubmergenceBuffer_ != nullptr) {
        SDL_GPUBuffer* fragmentStorageBuffers[2] = {materialTableBuffer, cameraSubmergenceBuffer_};
        SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, fragmentStorageBuffers, 2U);
    }

    const glm::vec4 orbitalGlobeParameters = glm::vec4{
        engine::globe::orbitalGlobeRenderRadius,
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters),
        kOrbitalGlobeRadialReliefScale,
        static_cast<float>(worldState.surfaceAnchor.hostingPlanetCellIndex),
    };
    bool drewOrbitalGlobe = false;
    if (isOrbitalGlobe) {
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
                globeUniforms.flatMapScale = glm::vec4{1.0f, 1.0f, static_cast<float>(kOrbitalGlobeSubdivMultiplier), 0.0f};
                SDL_PushGPUVertexUniformData(commandBuffer, 0U, &globeUniforms, sizeof(globeUniforms));
                SDL_DrawGPUPrimitives(
                    renderPass,
                    sphereVertexCount * kOrbitalGlobeSubdivMultiplier,
                    1U,
                    0U,
                    0U
                );
                drewOrbitalGlobe = true;
            }
        }
    } else if (surfaceColumnsPipeline_ != nullptr) {
        if (drawLocalSurfaceDomains) {
            SDL_BindGPUGraphicsPipeline(renderPass, surfaceColumnsPipeline_);
            SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &visibleQuadsBuffer_, 1U);

            SurfaceVertexUniforms surfaceUniforms{};
            surfaceUniforms.viewProjectionMatrix = extendLocalColorDepthRange(residentSurfaceViewProjectionMatrix);
            surfaceUniforms.maximumQuadCapacity = kMaximumVisibleQuadCapacity;
            SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
            SDL_DrawGPUPrimitivesIndirect(renderPass, indirectDrawCommandBuffer_, 0U, 1U);
        }

        // Render the 1:1 authoritative dual Delaunay planet sphere (25 deg 16x near ground, 55 deg 4x mid-altitude,
        // full 360 deg 1x planet globe from orbital space) so flying from ground to space is 100% seamless (#107, #108).
        if (orbitalGlobePipeline_ != nullptr && horizonGlobeVertexBuffer_ != nullptr && horizonGlobeVertexCount_ > 0U) {
            const float clipHalfSpanMeters =
                drawLocalSurfaceDomains ? static_cast<float>(engine::gpu::gpuSurfaceHorizonClipHalfExtentMeters) : 0.0f;
            const float horizonRadialBiasMeters = drawLocalSurfaceDomains ? -0.5f : 0.0f;
            const std::uint32_t subdivMultiplier =
                (targetHorizonTier == 0U) ? 16U : ((targetHorizonTier == 1U) ? 4U : 1U);
            const glm::vec4 remEast = gpuSimulationEngine.domainShiftRemainderEastMeters();
            const glm::vec4 remNorth = gpuSimulationEngine.domainShiftRemainderNorthMeters();
            const float primaryThermoMaterialIndex = static_cast<float>(
                derivean::simulation::material::computeGpuMaterialTableIndex(
                    worldState.currentPlanetState.primaryFluidMaterial
                )
            );

            WorldFragmentUniforms horizonFragmentUniforms = fragmentUniforms;
            horizonFragmentUniforms.viewFlags = glm::vec4{0.0f, 1.0f, clipHalfSpanMeters, atmosphericWeight};
            horizonFragmentUniforms.horizonClipCenterAndPlanetRadius = glm::vec4{
                -remEast.w - static_cast<float>(pendingSurfaceShiftEastMeters),
                -remNorth.w - static_cast<float>(pendingSurfaceShiftNorthMeters),
                static_cast<float>(worldState.planetConfiguration.planetRadiusMeters),
                0.0f,
            };
            if (hasPendingSurfaceShift) {
                horizonFragmentUniforms.surfaceGrain = buildSurfaceGrainUniforms(
                    worldState.surfaceAnchor.grainOriginEastMeters, worldState.surfaceAnchor.grainOriginNorthMeters
                );
            }
            horizonFragmentUniforms.cameraPositionAndExposure = glm::vec4{cameraPositionMeters, cameraExposure};
            SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &horizonFragmentUniforms, sizeof(horizonFragmentUniforms));

            SDL_BindGPUGraphicsPipeline(renderPass, orbitalGlobePipeline_);

            GlobeVertexUniforms horizonGlobeUniforms{};
            horizonGlobeUniforms.viewProjectionMatrix = extendLocalColorDepthRange(viewProjectionMatrix);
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
            if (targetHorizonTier == 0U && nearHorizonGlobeVertexBuffer_ != nullptr && nearHorizonGlobeVertexCount_ > 0U &&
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
                    static_cast<float>(kNearHorizonSubdivMultiplier),
                };
                horizonGlobeUniforms.surfaceAnchorNorthAndBias = glm::vec4{
                    static_cast<float>(worldState.surfaceAnchor.northAxis.coordinateX),
                    static_cast<float>(worldState.surfaceAnchor.northAxis.coordinateY),
                    static_cast<float>(worldState.surfaceAnchor.northAxis.coordinateZ),
                    drawLocalSurfaceDomains ? -0.05f : 0.0f,
                };
                SDL_PushGPUVertexUniformData(commandBuffer, 0U, &horizonGlobeUniforms, sizeof(horizonGlobeUniforms));
                SDL_DrawGPUPrimitives(renderPass, nearHorizonGlobeVertexCount_ * kNearHorizonSubdivMultiplier, 1U, 0U, 0U);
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
                if (targetHorizonTier == 1U) {
                    horizonGlobeUniforms.flatMapScale.w = glm::smoothstep(
                        kHorizonParentBlendStartAltitudeMeters, kHorizonCoarseAltitudeMeters, cameraAltitudeMeters
                    );
                }
                SDL_PushGPUVertexUniformData(commandBuffer, 0U, &horizonGlobeUniforms, sizeof(horizonGlobeUniforms));
                SDL_DrawGPUPrimitives(renderPass, horizonGlobeVertexCount_ * subdivMultiplier, 1U, 0U, 0U);
            }
        }
    }

    // Draw full-screen Reversed-Z far-plane sky dome (z = 0.0, depth test >=, depth write off) strictly behind
    // uncovered sky pixels. Skip in 2:1 Flat Map mode to preserve a clean cartographic backdrop without 3D sun overlay.
    if (shouldDrawSkyDome) {
        SDL_BindGPUGraphicsPipeline(renderPass, skyDomePipeline_);
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &skyDomeUniforms, sizeof(skyDomeUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &skyDomeUniforms, sizeof(skyDomeUniforms));
        SDL_DrawGPUPrimitives(renderPass, 3U, 1U, 0U, 0U);
    }

    SDL_EndGPURenderPass(renderPass);
    orbitalGlobeDepthRecorded_ = drewOrbitalGlobe && !worldState.cameraState.orbitalFlatMapEnabled;
    if (drewOrbitalGlobe) {
        drawOrbitalPlayerMarker(
            commandBuffer, orbitalPlayerMarkerPipeline_, colorTargetTexture, viewportSizePixels,
            worldState, gpuSimulationEngine, playerMapPose, viewProjectionMatrix, cameraPositionMeters, orbitalGlobeParameters,
            kOrbitalGlobeSubdivision, markerDisplayScale
        );
    }
    return true;
}

} // namespace derivean::render::world
