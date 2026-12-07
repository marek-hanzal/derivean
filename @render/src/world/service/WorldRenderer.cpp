// Cohesive GPU-driven SCVT globe, adaptive N=48 near-collar + 3-tier watertight 1:1 Delaunay surface-to-space horizon sphere, live seam patch, and indirect frustum-culled surface renderer (775 lines).
#include "world/service/WorldRenderer.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuPlanetGlobeVertex.hpp"
#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voxel/constant/VoxelConstants.hpp"
#include "world/type/GlobeVertexUniforms.hpp"
#include "world/type/SurfaceCullUniforms.hpp"
#include "world/type/SurfaceVertexUniforms.hpp"
#include "world/type/WorldFragmentUniforms.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>
#include <queue>
#include <unordered_set>
#include <utility>
#include <vector>

namespace derivean::render::world {

namespace {

constexpr float kOrbitalGlobeRenderRadius = 10.0f;
constexpr float kOrbitalGlobeRadialReliefScale = 0.00012f;
constexpr std::uint32_t kMaximumVisibleQuadCapacity = 1500000U;
constexpr std::uint32_t kSurfaceRenderQuadByteSize = 64U;
constexpr std::uint32_t kMaxHorizonSeamTriangles = engine::gpu::kMaxSurfacePlanetPatchTriangles;
constexpr std::uint32_t kNearHorizonSubdivN = 48U;
constexpr std::uint32_t kNearHorizonSubdivMultiplier = kNearHorizonSubdivN * kNearHorizonSubdivN;

struct alignas(16) GpuHorizonSeamTriangle {
    std::array<float, 3> dualBasis0{};
    std::uint32_t cellIndex0 = 0U;
    std::array<float, 3> dualBasis1{};
    std::uint32_t cellIndex1 = 0U;
    std::array<float, 3> dualBasis2{};
    std::uint32_t cellIndex2 = 0U;
};
static_assert(sizeof(GpuHorizonSeamTriangle) == 48U);

// Gribb & Hartmann (2001) clip-space frustum plane extraction for Reversed-Z (z_ndc in [0, 1]).
std::array<glm::vec4, 6> extractReversedZFrustumPlanes(const glm::mat4& viewProjectionMatrix) noexcept {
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
        row3 - row2, // Near (Reversed-Z: z <= w)
        row2,        // Far  (Reversed-Z: z >= 0)
    };
    for (glm::vec4& plane : planes) {
        const float normalLength = glm::length(glm::vec3{plane.x, plane.y, plane.z});
        if (normalLength > 1.0e-6f) {
            plane /= normalLength;
        }
    }
    return planes;
}

SDL_GPUGraphicsPipeline* createVertexPullingPipeline(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUShader* vertexShader,
    SDL_GPUShader* fragmentShader,
    SDL_GPUTextureFormat swapchainFormat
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
    pipelineInfo.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_BACK;
    pipelineInfo.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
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

    SDL_GPUShader* globeVertexShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
        .resourcePath = "shader/world/PlanetGlobeGpu.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .samplerCount = 0U,
        .storageBufferCount = 2U,
        .uniformBufferCount = 1U,
    });
    SDL_GPUShader* surfaceVertexShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
        .resourcePath = "shader/world/SurfaceColumnGpu.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .samplerCount = 0U,
        .storageBufferCount = 1U,
        .uniformBufferCount = 1U,
    });
    SDL_GPUShader* fragmentShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
        .resourcePath = "shader/world/ContinuumSurface.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 0U,
        .storageBufferCount = 1U,
        .uniformBufferCount = 1U,
    });

    if (globeVertexShader == nullptr || surfaceVertexShader == nullptr || fragmentShader == nullptr) {
        if (globeVertexShader != nullptr) SDL_ReleaseGPUShader(gpuDevice_, globeVertexShader);
        if (surfaceVertexShader != nullptr) SDL_ReleaseGPUShader(gpuDevice_, surfaceVertexShader);
        if (fragmentShader != nullptr) SDL_ReleaseGPUShader(gpuDevice_, fragmentShader);
        return false;
    }

    orbitalGlobePipeline_ =
        createVertexPullingPipeline(gpuDevice_, globeVertexShader, fragmentShader, graphicsDevice.swapchainFormat());
    surfaceColumnsPipeline_ =
        createVertexPullingPipeline(gpuDevice_, surfaceVertexShader, fragmentShader, graphicsDevice.swapchainFormat());
    SDL_ReleaseGPUShader(gpuDevice_, globeVertexShader);
    SDL_ReleaseGPUShader(gpuDevice_, surfaceVertexShader);
    SDL_ReleaseGPUShader(gpuDevice_, fragmentShader);

    surfaceEmitQuadsPipeline_ = graphicsDevice.createEmbeddedComputePipeline(device::ComputePipelineSpecification{
        .resourcePath = "shader/simulation/SurfaceEmitVisibleQuads.comp",
        .readOnlyStorageBufferCount = 3U,
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });

    SDL_GPUBufferCreateInfo visibleQuadsInfo{
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        kMaximumVisibleQuadCapacity * kSurfaceRenderQuadByteSize,
        0U,
    };
    SDL_GPUBufferCreateInfo indirectBufferInfo{
        SDL_GPU_BUFFERUSAGE_INDIRECT | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        static_cast<std::uint32_t>(sizeof(SDL_GPUIndirectDrawCommand)),
        0U,
    };
    SDL_GPUTransferBufferCreateInfo resetTransferInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        static_cast<std::uint32_t>(sizeof(SDL_GPUIndirectDrawCommand)),
        0U,
    };
    const std::uint32_t seamPatchBytes =
        kMaxHorizonSeamTriangles * static_cast<std::uint32_t>(sizeof(GpuHorizonSeamTriangle));
    SDL_GPUBufferCreateInfo seamPatchBufferInfo{
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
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
    horizonSeamPatchBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &seamPatchBufferInfo);
    horizonSeamPatchUploadBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &seamPatchTransferInfo);

    if (orbitalGlobePipeline_ == nullptr || surfaceColumnsPipeline_ == nullptr ||
        surfaceEmitQuadsPipeline_ == nullptr || visibleQuadsBuffer_ == nullptr ||
        indirectDrawCommandBuffer_ == nullptr || indirectResetTransferBuffer_ == nullptr ||
        horizonSeamPatchBuffer_ == nullptr || horizonSeamPatchUploadBuffer_ == nullptr) {
        std::fprintf(stderr, "[render] Failed to initialize WorldRenderer GPU indirect pipelines: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    return true;
}

void WorldRenderer::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    if (orbitalGlobePipeline_ != nullptr) {
        SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, orbitalGlobePipeline_);
        orbitalGlobePipeline_ = nullptr;
    }
    if (surfaceColumnsPipeline_ != nullptr) {
        SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, surfaceColumnsPipeline_);
        surfaceColumnsPipeline_ = nullptr;
    }
    if (surfaceEmitQuadsPipeline_ != nullptr) {
        SDL_ReleaseGPUComputePipeline(gpuDevice_, surfaceEmitQuadsPipeline_);
        surfaceEmitQuadsPipeline_ = nullptr;
    }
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

void WorldRenderer::drawWorld(
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUTexture* colorTargetTexture,
    SDL_GPUTexture* depthTargetTexture,
    const simulation::GpuSimulationEngine& gpuSimulationEngine,
    const engine::world::SimulationWorldState& worldState,
    const glm::mat4& viewProjectionMatrix,
    const glm::vec3& cameraPositionMeters,
    const glm::vec3& shadingDirectionUnit
) const {
    if (commandBuffer == nullptr || colorTargetTexture == nullptr || depthTargetTexture == nullptr) {
        return;
    }

    const bool isOrbitalGlobe = (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe);

    // Adaptive 3-tier watertight dual Delaunay planet cap so flying from ground level to 30,000 km space
    // always renders the entire visible planetary sphere seamlessly without cutoff (#107, #108):
    // - Tier 0 (alt <= 60 km): 25 deg cap, 1-to-16 subdivision (~15 m chord sag)
    // - Tier 1 (60 km < alt <= 400 km): 55 deg cap, 1-to-4 subdivision
    // - Tier 2 (alt > 400 km, orbital space): full 360 deg planet sphere, 1-to-1 Delaunay (~245k verts)
    const float cameraAltitudeMeters = std::max(0.0f, cameraPositionMeters.y);
    const std::uint32_t targetHorizonTier =
        (cameraAltitudeMeters > 400000.0f) ? 2U : ((cameraAltitudeMeters > 60000.0f) ? 1U : 0U);
    const bool drawLocalSurfaceDomains = (cameraAltitudeMeters <= 40000.0f);

    // GPU-driven frustum + back-face + exposed-riser culling pass before the surface render pass.
    if (!isOrbitalGlobe && surfaceEmitQuadsPipeline_ != nullptr) {
        const SDL_GPUIndirectDrawCommand resetCommand{0U, 1U, 0U, 0U};
        if (void* mappedReset = SDL_MapGPUTransferBuffer(gpuDevice_, indirectResetTransferBuffer_, true)) {
            std::memcpy(mappedReset, &resetCommand, sizeof(resetCommand));
            SDL_UnmapGPUTransferBuffer(gpuDevice_, indirectResetTransferBuffer_);
        }
        SDL_GPUCopyPass* resetPass = SDL_BeginGPUCopyPass(commandBuffer);
        SDL_GPUTransferBufferLocation resetSource{indirectResetTransferBuffer_, 0U};
        SDL_GPUBufferRegion resetDestination{indirectDrawCommandBuffer_, 0U, static_cast<std::uint32_t>(sizeof(resetCommand))};
        SDL_UploadToGPUBuffer(resetPass, &resetSource, &resetDestination, false);

        const auto& planetGrid = worldState.planetGrid;
        if (planetGrid.totalCellCount > 0U && !planetGrid.cellDirections.empty() && !planetGrid.triangles.empty()) {
            const glm::vec3 anchorUp{
                static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateX),
                static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateY),
                static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateZ),
            };
            const glm::vec3 anchorEast{
                static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateX),
                static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateY),
                static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateZ),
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
                            static_cast<float>(dir.coordinateX),
                            static_cast<float>(dir.coordinateY),
                            static_cast<float>(dir.coordinateZ),
                            0.0f,
                            static_cast<float>(dir.coordinateX),
                            static_cast<float>(dir.coordinateY),
                            static_cast<float>(dir.coordinateZ),
                            cellIndex,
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
                    cachedHorizonCapAnchor_ = anchorUp;
                    cachedHorizonPlanetCellCount_ = planetGrid.totalCellCount;
                    cachedHorizonCapTier_ = targetHorizonTier;
                    cachedHorizonFirstCellDirection_ = firstCellDir;
                }
                if (needsNearCollarRebuild) {
                    uploadVertexList(
                        nearCollarVertices, nearHorizonGlobeVertexBuffer_, nearHorizonGlobeUploadBuffer_,
                        nearHorizonGlobeVertexCapacity_, nearHorizonGlobeVertexCount_
                    );
                    cachedNearHorizonCapAnchor_ = anchorUp;
                }
            }

            // Upload the 48 closest spherical Delaunay triangles in the active anchor ENU basis so
            // SurfaceEmitVisibleQuads smoothly morphs D3's outer collar onto exact live planetary elevation (#108).
            const bool needsSeamPatchRebuild =
                drawLocalSurfaceDomains &&
                ((horizonSeamTriangleCount_ == 0U) ||
                 (cachedSeamPatchPlanetCellCount_ != planetGrid.totalCellCount) ||
                 (glm::length(anchorUp - cachedSeamPatchAnchorUp_) > 1.0e-7f) ||
                 (glm::length(anchorEast - cachedSeamPatchAnchorEast_) > 1.0e-7f));
            if (needsSeamPatchRebuild && horizonSeamPatchBuffer_ != nullptr && horizonSeamPatchUploadBuffer_ != nullptr) {
                const auto anchorLoc =
                    derivean::simulation::sphere::locateDelaunayBarycentric(planetGrid, worldState.surfaceAnchor.anchorDirection);
                std::array<GpuHorizonSeamTriangle, kMaxHorizonSeamTriangles> seamTriangles{};
                std::uint32_t seamCount = 0U;
                if (anchorLoc.triangleIndex < static_cast<std::uint32_t>(planetGrid.triangles.size())) {
                    using Candidate = std::pair<double, std::uint32_t>;
                    std::priority_queue<Candidate> frontier;
                    std::unordered_set<std::uint32_t> visited;
                    visited.reserve(kMaxHorizonSeamTriangles * 3U);
                    const auto pushCand = [&](std::uint32_t triIdx) {
                        if (triIdx >= static_cast<std::uint32_t>(planetGrid.triangles.size()) || !visited.insert(triIdx).second) {
                            return;
                        }
                        const auto& t = planetGrid.triangles[triIdx];
                        const double bestDot = std::max(
                            derivean::simulation::math::computeDotProduct(
                                planetGrid.cellDirections[t.vertexIndices[0]], worldState.surfaceAnchor.anchorDirection
                            ),
                            std::max(
                                derivean::simulation::math::computeDotProduct(
                                    planetGrid.cellDirections[t.vertexIndices[1]], worldState.surfaceAnchor.anchorDirection
                                ),
                                derivean::simulation::math::computeDotProduct(
                                    planetGrid.cellDirections[t.vertexIndices[2]], worldState.surfaceAnchor.anchorDirection
                                )
                            )
                        );
                        frontier.emplace(bestDot, triIdx);
                    };
                    pushCand(anchorLoc.triangleIndex);
                    while (!frontier.empty() && seamCount < kMaxHorizonSeamTriangles) {
                        const std::uint32_t triIdx = frontier.top().second;
                        frontier.pop();
                        const auto& tri = planetGrid.triangles[triIdx];
                        for (const std::uint32_t nb : tri.neighborTriangleIndices) {
                            pushCand(nb);
                        }
                        const std::uint32_t i0 = tri.vertexIndices[0];
                        const std::uint32_t i1 = tri.vertexIndices[1];
                        const std::uint32_t i2 = tri.vertexIndices[2];
                        const auto& v0 = planetGrid.cellDirections[i0];
                        const auto& v1 = planetGrid.cellDirections[i1];
                        const auto& v2 = planetGrid.cellDirections[i2];
                        const auto c0 = derivean::simulation::math::computeCrossProduct(v1, v2);
                        const auto c1 = derivean::simulation::math::computeCrossProduct(v2, v0);
                        const auto c2 = derivean::simulation::math::computeCrossProduct(v0, v1);
                        const double det = derivean::simulation::math::computeDotProduct(v0, c0);
                        if (std::abs(det) < 1.0e-18) {
                            continue;
                        }
                        const double invDet = 1.0 / det;
                        const auto projectVec = [&](const derivean::simulation::math::Vector3Double& vec) {
                            const auto s = derivean::simulation::math::scaleVector(vec, invDet);
                            return std::array<float, 3>{
                                static_cast<float>(derivean::simulation::math::computeDotProduct(s, worldState.surfaceAnchor.eastAxis)),
                                static_cast<float>(derivean::simulation::math::computeDotProduct(s, worldState.surfaceAnchor.northAxis)),
                                static_cast<float>(derivean::simulation::math::computeDotProduct(s, worldState.surfaceAnchor.upAxis)),
                            };
                        };
                        seamTriangles[seamCount++] = GpuHorizonSeamTriangle{
                            projectVec(c0), i0,
                            projectVec(c1), i1,
                            projectVec(c2), i2,
                        };
                    }
                }
                if (seamCount > 0U) {
                    const std::uint32_t bytes =
                        seamCount * static_cast<std::uint32_t>(sizeof(GpuHorizonSeamTriangle));
                    if (void* mapped = SDL_MapGPUTransferBuffer(gpuDevice_, horizonSeamPatchUploadBuffer_, true)) {
                        std::memcpy(mapped, seamTriangles.data(), bytes);
                        SDL_UnmapGPUTransferBuffer(gpuDevice_, horizonSeamPatchUploadBuffer_);
                        SDL_GPUTransferBufferLocation src{horizonSeamPatchUploadBuffer_, 0U};
                        SDL_GPUBufferRegion dst{horizonSeamPatchBuffer_, 0U, bytes};
                        SDL_UploadToGPUBuffer(resetPass, &src, &dst, false);
                        horizonSeamTriangleCount_ = seamCount;
                        cachedSeamPatchAnchorUp_ = anchorUp;
                        cachedSeamPatchAnchorEast_ = anchorEast;
                        cachedSeamPatchPlanetCellCount_ = planetGrid.totalCellCount;
                    }
                }
            }
        }
        SDL_EndGPUCopyPass(resetPass);

        if (drawLocalSurfaceDomains) {
            SDL_GPUStorageBufferReadWriteBinding outputBindings[2] = {
                SDL_GPUStorageBufferReadWriteBinding{visibleQuadsBuffer_, false},
                SDL_GPUStorageBufferReadWriteBinding{indirectDrawCommandBuffer_, false},
            };
            SDL_GPUComputePass* cullPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, outputBindings, 2U);
            SDL_BindGPUComputePipeline(cullPass, surfaceEmitQuadsPipeline_);
            SDL_GPUBuffer* cullReadBuffers[3] = {
                gpuSimulationEngine.activeSurfaceCellStateBuffer(),
                horizonSeamPatchBuffer_,
                gpuSimulationEngine.activePlanetCellStateBuffer(),
            };
            SDL_BindGPUComputeStorageBuffers(cullPass, 0U, cullReadBuffers, 3U);

            SurfaceCullUniforms cullUniforms{};
            cullUniforms.frustumPlanes = extractReversedZFrustumPlanes(viewProjectionMatrix);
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
                cameraPositionMeters,
                static_cast<float>(worldState.planetConfiguration.planetRadiusMeters),
            };
            cullUniforms.maximumQuadCapacity = kMaximumVisibleQuadCapacity;
            cullUniforms.planetReferenceFluidDepthMeters =
                static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters);
            cullUniforms.horizonSeamTriangleCount = horizonSeamTriangleCount_;
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cullUniforms, sizeof(cullUniforms));
            SDL_DispatchGPUCompute(cullPass, 64U, 64U, engine::gpu::gpuSurfaceDomainCount);
            SDL_EndGPUComputePass(cullPass);
        }
    }

    SDL_GPUColorTargetInfo colorTarget{};
    colorTarget.texture = colorTargetTexture;
    colorTarget.clear_color = {0.015f, 0.014f, 0.022f, 1.0f};
    colorTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    colorTarget.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPUDepthStencilTargetInfo depthTarget{};
    depthTarget.texture = depthTargetTexture;
    depthTarget.clear_depth = 0.0f; // Reversed-Z far plane
    depthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    depthTarget.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, &depthTarget);

    const auto wrapGrainCoord = [](double meters) noexcept -> float {
        constexpr double kRepeat = 4096.0;
        double wrapped = std::fmod(meters, kRepeat);
        if (wrapped < 0.0) {
            wrapped += kRepeat;
        }
        return static_cast<float>(wrapped);
    };
    const glm::vec4 grainOrigin{
        wrapGrainCoord(worldState.surfaceAnchor.grainOriginEastMeters),
        wrapGrainCoord(worldState.surfaceAnchor.grainOriginNorthMeters),
        0.0f,
        0.0f,
    };

    WorldFragmentUniforms fragmentUniforms{};
    fragmentUniforms.viewFlags = glm::vec4{isOrbitalGlobe ? 1.0f : 0.0f, 0.0f, 0.0f, 0.0f};
    fragmentUniforms.shadingDirection = glm::vec4{shadingDirectionUnit, 0.0f};
    fragmentUniforms.grainOriginMeters = grainOrigin;
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &fragmentUniforms, sizeof(fragmentUniforms));

    SDL_GPUBuffer* materialTableBuffer = gpuSimulationEngine.materialTableBuffer();
    if (materialTableBuffer != nullptr) {
        SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, &materialTableBuffer, 1U);
    }

    if (isOrbitalGlobe) {
        if (orbitalGlobePipeline_ != nullptr && gpuSimulationEngine.planetGlobeVertexCount() > 0U) {
            SDL_BindGPUGraphicsPipeline(renderPass, orbitalGlobePipeline_);
            SDL_GPUBuffer* vertexStorageBuffers[2] = {
                gpuSimulationEngine.planetGlobeVertexBuffer(),
                gpuSimulationEngine.activePlanetCellStateBuffer(),
            };
            SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexStorageBuffers, 2U);

            GlobeVertexUniforms globeUniforms{};
            globeUniforms.viewProjectionMatrix = viewProjectionMatrix;
            globeUniforms.globeParameters = glm::vec4{
                kOrbitalGlobeRenderRadius,
                static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters),
                kOrbitalGlobeRadialReliefScale,
                static_cast<float>(worldState.surfaceAnchor.hostingPlanetCellIndex),
            };
            SDL_PushGPUVertexUniformData(commandBuffer, 0U, &globeUniforms, sizeof(globeUniforms));
            SDL_DrawGPUPrimitives(renderPass, gpuSimulationEngine.planetGlobeVertexCount(), 1U, 0U, 0U);
        }
    } else if (surfaceColumnsPipeline_ != nullptr) {
        if (drawLocalSurfaceDomains) {
            SDL_BindGPUGraphicsPipeline(renderPass, surfaceColumnsPipeline_);
            SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &visibleQuadsBuffer_, 1U);

            SurfaceVertexUniforms surfaceUniforms{};
            surfaceUniforms.viewProjectionMatrix = viewProjectionMatrix;
            surfaceUniforms.maximumQuadCapacity = kMaximumVisibleQuadCapacity;
            SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
            SDL_DrawGPUPrimitivesIndirect(renderPass, indirectDrawCommandBuffer_, 0U, 1U);
        }

        // Render the 1:1 authoritative dual Delaunay planet sphere (25 deg 16x near ground, 55 deg 4x mid-altitude,
        // full 360 deg 1x planet globe from orbital space) so flying from ground to space is 100% seamless (#107, #108).
        if (orbitalGlobePipeline_ != nullptr && horizonGlobeVertexBuffer_ != nullptr && horizonGlobeVertexCount_ > 0U) {
            const float clipHalfSpanMeters = drawLocalSurfaceDomains ? 16320.0f : 0.0f;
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

            WorldFragmentUniforms horizonFragmentUniforms{};
            horizonFragmentUniforms.viewFlags = glm::vec4{0.0f, 1.0f, clipHalfSpanMeters, 0.0f};
            horizonFragmentUniforms.shadingDirection = glm::vec4{shadingDirectionUnit, 0.0f};
            horizonFragmentUniforms.horizonClipCenter = glm::vec4{-remEast.w, -remNorth.w, 0.0f, 0.0f};
            horizonFragmentUniforms.grainOriginMeters = grainOrigin;
            SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &horizonFragmentUniforms, sizeof(horizonFragmentUniforms));

            SDL_BindGPUGraphicsPipeline(renderPass, orbitalGlobePipeline_);

            GlobeVertexUniforms horizonGlobeUniforms{};
            horizonGlobeUniforms.viewProjectionMatrix = viewProjectionMatrix;
            horizonGlobeUniforms.globeParameters = glm::vec4{
                kOrbitalGlobeRenderRadius,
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
            if (targetHorizonTier == 0U && nearHorizonGlobeVertexBuffer_ != nullptr && nearHorizonGlobeVertexCount_ > 0U) {
                SDL_GPUBuffer* nearBuffers[2] = {
                    nearHorizonGlobeVertexBuffer_,
                    gpuSimulationEngine.activePlanetCellStateBuffer(),
                };
                SDL_BindGPUVertexStorageBuffers(renderPass, 0U, nearBuffers, 2U);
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
            SDL_GPUBuffer* vertexStorageBuffers[2] = {
                horizonGlobeVertexBuffer_,
                gpuSimulationEngine.activePlanetCellStateBuffer(),
            };
            SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexStorageBuffers, 2U);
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
            SDL_PushGPUVertexUniformData(commandBuffer, 0U, &horizonGlobeUniforms, sizeof(horizonGlobeUniforms));
            SDL_DrawGPUPrimitives(renderPass, horizonGlobeVertexCount_ * subdivMultiplier, 1U, 0U, 0U);
        }
    }

    SDL_EndGPURenderPass(renderPass);
}

} // namespace derivean::render::world
