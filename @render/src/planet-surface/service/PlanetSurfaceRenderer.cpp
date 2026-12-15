#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include "device/fn/UploadDeviceResources.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>
#include <span>
#include <thread>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr std::uint32_t verticesPerSide = cellsPerSurfaceChunkSide + 1U;
constexpr std::uint32_t surfaceIndicesCount = cellsPerSurfaceChunkSide * cellsPerSurfaceChunkSide * 6U;

[[nodiscard]] constexpr auto buildSurfaceIndexGrid() noexcept {
    std::array<std::uint16_t, surfaceIndicesCount> indices{};
    std::size_t index = 0U;
    for (std::uint32_t row = 0U; row < cellsPerSurfaceChunkSide; ++row) {
        for (std::uint32_t column = 0U; column < cellsPerSurfaceChunkSide; ++column) {
            const auto corner = static_cast<std::uint16_t>(row * verticesPerSide + column);
            const auto nextRow = static_cast<std::uint16_t>(corner + verticesPerSide);
            indices[index++] = corner;
            indices[index++] = nextRow;
            indices[index++] = static_cast<std::uint16_t>(corner + 1U);
            indices[index++] = static_cast<std::uint16_t>(corner + 1U);
            indices[index++] = nextRow;
            indices[index++] = static_cast<std::uint16_t>(nextRow + 1U);
        }
    }
    return indices;
}

} // namespace

PlanetSurfaceRenderer::~PlanetSurfaceRenderer() {
    release();
}

void PlanetSurfaceRenderer::release() noexcept {
    releaseSurfaceGeometryGpuBuffer(device_, dynamicBuffer_);
    releaseSurfaceGeometryGpuBuffer(device_, staticBuffer_);
    if (device_ != nullptr && indices_ != nullptr) {
        SDL_ReleaseGPUBuffer(device_, indices_);
        indices_ = nullptr;
    }
    device_ = nullptr;
    surfacePipeline_ = nullptr;
    skyPipeline_ = nullptr;
    cullingCache_.entries.clear();
    cullingCache_.hasIdentity = false;
    chunkCache_.clear();
    lastUploadedStaticChunks_.clear();
    hasUploadedStaticBuffer_ = false;
    hasUploadedDynamicBuffer_ = false;
}

void PlanetSurfaceRenderer::prepareSurfaceGeometry(const SurfaceExplorer& explorer, double radiusMeters,
                                                   const SurfaceRelief* relief, bool& staticUploadRequiredOut,
                                                   bool& dynamicUploadRequiredOut) {
    const auto remeshStarted = std::chrono::steady_clock::now();
    chunkCache_.beginFrame();
    staticChunks_.clear();
    dynamicCandidates_.clear();
    resolvedDynamicEntries_.clear();
    lastRemeshedStaticChunkCount_ = 0U;
    lastRemeshedDynamicChunkCount_ = 0U;

    const LocalSurfaceFlowSnapshot* activeFlow =
        (relief != nullptr && relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow))
            ? relief->localFlow.get()
            : nullptr;

    if (activeFlow == nullptr) {
        staticChunks_.assign(visibleChunks_.begin(), visibleChunks_.end());
        dynamicBuffer_.drawCounts = {};
        hasUploadedDynamicBuffer_ = false;
        dynamicUploadRequiredOut = false;
    } else {
        for (const glm::vec4 chunk : visibleChunks_) {
            const double spacingMeters = static_cast<double>(chunk.z) / static_cast<double>(cellsPerSurfaceChunkSide);
            const double borderPaddingMeters = 2.0 * spacingMeters;
            const glm::dvec2 minimum{static_cast<double>(chunk.x) - borderPaddingMeters,
                                     static_cast<double>(chunk.y) - borderPaddingMeters};
            const glm::dvec2 maximum{static_cast<double>(chunk.x) + static_cast<double>(chunk.z) + borderPaddingMeters,
                                     static_cast<double>(chunk.y) + static_cast<double>(chunk.z) + borderPaddingMeters};
            if (chartBoundsOverlapLocalSurfaceFlow(*activeFlow, explorer, radiusMeters, minimum, maximum)) {
                dynamicCandidates_.push_back(chunk);
            } else {
                staticChunks_.push_back(chunk);
            }
        }
        bool dynamicChanged = false;
        chunkCache_.resolveDynamicChunks(dynamicCandidates_, explorer, radiusMeters, *relief, *activeFlow,
                                         workQueue_.get(), staticFallbackChunks_, dynamicBakedChunks_,
                                         resolvedDynamicEntries_, lastRemeshedDynamicChunkCount_, dynamicChanged);
        staticChunks_.insert(staticChunks_.end(), staticFallbackChunks_.begin(), staticFallbackChunks_.end());
        if (resolvedDynamicEntries_.empty()) {
            dynamicBuffer_.drawCounts = {};
            hasUploadedDynamicBuffer_ = false;
            dynamicUploadRequiredOut = false;
        } else {
            dynamicUploadRequiredOut = dynamicChanged || !hasUploadedDynamicBuffer_;
        }
    }

    chunkCache_.resolveStaticChunks(staticChunks_, explorer, radiusMeters, relief, workQueue_.get(),
                                    resolvedStaticEntries_, lastRemeshedStaticChunkCount_);
    const bool staticUnchanged = hasUploadedStaticBuffer_ && lastRemeshedStaticChunkCount_ == 0U &&
                                 lastUploadedStaticEpoch_ == chunkCache_.cacheEpoch() &&
                                 lastUploadedStaticChunks_ == staticChunks_;
    staticUploadRequiredOut = !staticUnchanged;
    lastRemeshMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - remeshStarted).count();
}

bool PlanetSurfaceRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return SDL_SetError("PlanetSurfaceRenderer requires an initialized graphics device");
    }
    surfacePipeline_ = acquirePlanetSurfacePipeline(graphicsDevice, false);
    skyPipeline_ = acquirePlanetSurfacePipeline(graphicsDevice, true);
    constexpr auto indices = buildSurfaceIndexGrid();
    indices_ = device::uploadGpuBuffer(device_, SDL_GPU_BUFFERUSAGE_INDEX, std::as_bytes(std::span{indices}));
    if (surfacePipeline_ == nullptr || skyPipeline_ == nullptr || indices_ == nullptr) {
        release();
        return false;
    }
    if (!workQueue_) {
        const std::size_t hardwareThreads = std::thread::hardware_concurrency();
        const std::size_t workerThreadCount = std::clamp<std::size_t>(hardwareThreads / 2U, 1U, 6U);
        workQueue_ = std::make_unique<core::WorkQueue>(workerThreadCount);
    }
    return true;
}

bool PlanetSurfaceRenderer::draw(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget,
                                 SDL_GPUTexture* depthTarget, const SpaceSkyTextures& skyTextures,
                                 const SurfaceExplorer& explorer, const SurfaceChunkStream& stream, double radiusMeters,
                                 float aspectRatio, const SpaceSkyLayout& skyLayout, const SurfaceRelief* relief,
                                 const PlanetSurfaceDrawOptions& options) {
    if (device_ == nullptr || surfacePipeline_ == nullptr || skyPipeline_ == nullptr || colorTarget == nullptr ||
        depthTarget == nullptr) {
        return false;
    }
    constexpr float verticalFieldOfView = 62.0f * std::numbers::pi_v<float> / 180.0f;
    const float tangentHalfAngle = std::tan(0.5f * verticalFieldOfView);
    const auto view = readSurfaceExplorerView(explorer, radiusMeters, relief);
    selectVisibleSurfaceChunks(stream, view, radiusMeters, tangentHalfAngle, aspectRatio, visibleChunks_, relief,
                               &explorer, &cullingCache_);
    const glm::dvec3 viewUp = glm::cross(view.right, view.look);
    const PlanetSurfaceUniforms surface = buildPlanetSurfaceUniforms(explorer, view, viewUp, radiusMeters, aspectRatio,
                                                                     verticalFieldOfView, skyLayout, options);

    bool staticUploadRequired = false;
    bool dynamicUploadRequired = false;
    prepareSurfaceGeometry(explorer, radiusMeters, relief, staticUploadRequired, dynamicUploadRequired);

    const auto gpuEncodeStarted = std::chrono::steady_clock::now();
    lastUploadedGeometryBytes_ = 0U;
    if (staticUploadRequired) {
        std::size_t uploadedBytes = 0U;
        if (!uploadCachedSurfaceChunksToGpuBuffer(device_, commands, staticBuffer_, resolvedStaticEntries_,
                                                  uploadedBytes)) {
            return false;
        }
        lastUploadedGeometryBytes_ += uploadedBytes;
        lastUploadedStaticChunks_ = staticChunks_;
        lastUploadedStaticEpoch_ = chunkCache_.cacheEpoch();
        hasUploadedStaticBuffer_ = true;
    }
    if (dynamicUploadRequired) {
        std::size_t uploadedBytes = 0U;
        if (!uploadCachedSurfaceChunksToGpuBuffer(device_, commands, dynamicBuffer_, resolvedDynamicEntries_,
                                                  uploadedBytes)) {
            return false;
        }
        lastUploadedGeometryBytes_ += uploadedBytes;
        hasUploadedDynamicBuffer_ = true;
    }

    const PlanetSurfaceSkyUniforms sky = buildPlanetSurfaceSkyUniforms(
        explorer, view, viewUp, radiusMeters, tangentHalfAngle, aspectRatio, skyLayout, options);
    const SDL_GPUColorTargetInfo color{.texture = colorTarget,
                                       .clear_color = {0.010f, 0.012f, 0.018f, 1.0f},
                                       .load_op = SDL_GPU_LOADOP_CLEAR,
                                       .store_op = SDL_GPU_STOREOP_STORE};
    const SDL_GPUDepthStencilTargetInfo depth{.texture = depthTarget,
                                              .clear_depth = 0.0f,
                                              .load_op = SDL_GPU_LOADOP_CLEAR,
                                              .store_op = SDL_GPU_STOREOP_DONT_CARE,
                                              .stencil_load_op = SDL_GPU_LOADOP_DONT_CARE,
                                              .stencil_store_op = SDL_GPU_STOREOP_DONT_CARE};
    auto* pass = SDL_BeginGPURenderPass(commands, &color, 1U, &depth);
    if (pass == nullptr) {
        return false;
    }
    if (options.viewport && options.viewport->w > 0 && options.viewport->h > 0) {
        const SDL_GPUViewport gpuViewport{
            .x = static_cast<float>(options.viewport->x),
            .y = static_cast<float>(options.viewport->y),
            .w = static_cast<float>(options.viewport->w),
            .h = static_cast<float>(options.viewport->h),
            .min_depth = 0.0f,
            .max_depth = 1.0f,
        };
        SDL_SetGPUViewport(pass, &gpuViewport);
        SDL_SetGPUScissor(pass, &*options.viewport);
    }

    if (staticBuffer_.drawCounts.totalWordCount != 0U || dynamicBuffer_.drawCounts.totalWordCount != 0U) {
        SDL_BindGPUGraphicsPipeline(pass, surfacePipeline_);
        const SDL_GPUBufferBinding indexBinding{indices_, 0U};
        SDL_BindGPUIndexBuffer(pass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
        drawSurfaceGeometryGpuBuffer(pass, commands, surface, staticBuffer_);
        drawSurfaceGeometryGpuBuffer(pass, commands, surface, dynamicBuffer_);
    }

    SDL_BindGPUGraphicsPipeline(pass, skyPipeline_);
    skyTextures.bind(pass);
    SDL_PushGPUVertexUniformData(commands, 0U, &sky, sizeof(sky));
    SDL_PushGPUFragmentUniformData(commands, 0U, &sky, sizeof(sky));
    SDL_DrawGPUPrimitives(pass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(pass);
    lastGpuEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - gpuEncodeStarted).count();
    return true;
}

} // namespace derivean::render::world
