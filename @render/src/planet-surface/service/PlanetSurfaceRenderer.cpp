// Cohesive PlanetSurfaceRenderer GPU service (~391 lines): owns SDL_GPU surface/sky pipelines, index/storage buffer
// lifecycle, incremental per-chunk static/dynamic WorkQueue geometry caching, and reversed-Z 5-pass surface + sky
// rendering.
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/fn/UploadDeviceResources.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"
#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "regional-surface-geometry/fn/AppendRegionalSurfaceBatches.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/UpdateStaticSurfaceChunkCache.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <numbers>
#include <span>
#include <thread>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr std::uint32_t verticesPerSide = cellsPerSurfaceChunkSide + 1U;
constexpr std::uint32_t surfaceIndicesCount = cellsPerSurfaceChunkSide * cellsPerSurfaceChunkSide * 6U;
constexpr std::uint32_t transitionVertexCount = surfaceIndicesCount + 4U * cellsPerSurfaceChunkSide * 3U;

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
    if (device_ != nullptr) {
        if (transfer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, transfer_);
            transfer_ = nullptr;
        }
        if (chunks_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, chunks_);
            chunks_ = nullptr;
        }
        if (indices_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, indices_);
            indices_ = nullptr;
        }
    }
    device_ = nullptr;
    surfacePipeline_ = nullptr;
    skyPipeline_ = nullptr;
    chunkCapacityBytes_ = 0U;
    lastUploadedStaticChunks_.clear();
    lastUploadedBaseRevision_ = 0U;
    hasUploadedStaticGeometry_ = false;
    clearStaticSurfaceChunkCache(staticChunkCache_);
}

bool PlanetSurfaceRenderer::assembleCachedRegionalGeometry(PlanetSurfaceUniforms& uniforms,
                                                           const SurfaceExplorer& explorer, double radiusMeters,
                                                           const SurfaceRelief* relief) {
    const auto remeshStarted = std::chrono::steady_clock::now();
    staticChunks_.clear();
    dynamicChunks_.clear();

    const LocalSurfaceFlowSnapshot* activeFlow =
        (relief != nullptr && relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow))
            ? relief->localFlow.get()
            : nullptr;

    if (activeFlow == nullptr) {
        staticChunks_.assign(visibleChunks_.begin(), visibleChunks_.end());
    } else {
        for (const glm::vec4 chunk : visibleChunks_) {
            const double spacing = static_cast<double>(chunk.z) / static_cast<double>(cellsPerSurfaceChunkSide);
            const double borderPaddingMeters = 2.0 * spacing;
            const glm::dvec2 minimum{static_cast<double>(chunk.x) - borderPaddingMeters,
                                     static_cast<double>(chunk.y) - borderPaddingMeters};
            const glm::dvec2 maximum{static_cast<double>(chunk.x) + static_cast<double>(chunk.z) + borderPaddingMeters,
                                     static_cast<double>(chunk.y) + static_cast<double>(chunk.z) + borderPaddingMeters};
            if (chartBoundsOverlapLocalSurfaceFlow(*activeFlow, explorer, radiusMeters, minimum, maximum)) {
                dynamicChunks_.push_back(chunk);
            } else {
                staticChunks_.push_back(chunk);
            }
        }
    }

    const std::uint64_t baseRevision = relief != nullptr ? relief->baseRevision : 0U;
    const bool hasRelief = relief != nullptr;
    const bool reuseUploadedGeometry =
        hasUploadedStaticGeometry_ && dynamicChunks_.empty() && lastUploadedHadRelief_ == hasRelief &&
        lastUploadedBaseRevision_ == baseRevision && lastUploadedExplorerUp_ == explorer.up &&
        lastUploadedExplorerEast_ == explorer.east && lastUploadedRadiusMeters_ == radiusMeters &&
        lastUploadedStaticChunks_ == staticChunks_;
    if (reuseUploadedGeometry) {
        uniforms.regionalGeometry.x = lastUploadedRegionalOffsets_.x;
        uniforms.regionalGeometry.z = lastUploadedRegionalOffsets_.z;
        uniforms.regionalGeometry.w = lastUploadedRegionalOffsets_.w;
        uniforms.gapOffset = lastUploadedGapOffset_;
        lastRemeshMilliseconds_ =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - remeshStarted).count();
        return false;
    }

    assembleCachedStaticSurfaceChunks(staticChunkCache_, regionalGeometry_, dynamicGeometry_, staticChunks_, explorer,
                                      radiusMeters, relief, workQueue_.get(), scratchBatches_);
    if (!dynamicChunks_.empty()) {
        populateRegionalSurfaceGeometry(dynamicGeometry_, dynamicChunks_, explorer, radiusMeters, relief,
                                        workQueue_.get(), &scratchBatches_);
        appendRegionalSurfaceBatch(regionalGeometry_, dynamicGeometry_);
    }
    finalizeRegionalSurfaceGeometry(regionalGeometry_, uniforms);
    if (dynamicChunks_.empty()) {
        lastUploadedStaticChunks_ = staticChunks_;
        lastUploadedBaseRevision_ = baseRevision;
        lastUploadedExplorerUp_ = explorer.up;
        lastUploadedExplorerEast_ = explorer.east;
        lastUploadedRadiusMeters_ = radiusMeters;
        lastUploadedHadRelief_ = hasRelief;
        lastUploadedRegionalOffsets_ = uniforms.regionalGeometry;
        lastUploadedGapOffset_ = uniforms.gapOffset;
        hasUploadedStaticGeometry_ = true;
    } else {
        hasUploadedStaticGeometry_ = false;
    }
    lastRemeshMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - remeshStarted).count();
    return true;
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

bool PlanetSurfaceRenderer::uploadSurfaceGeometry(SDL_GPUCommandBuffer* commands) {
    if (regionalGeometry_.drawWords.empty()) {
        return true;
    }
    const auto byteCount = static_cast<std::uint32_t>(regionalGeometry_.drawWords.size() * sizeof(glm::vec4));
    if (chunkCapacityBytes_ < byteCount) {
        const auto capacity = std::bit_ceil(byteCount);
        const SDL_GPUBufferCreateInfo storageInformation{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, capacity, 0U};
        const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, capacity, 0U};
        auto* storage = SDL_CreateGPUBuffer(device_, &storageInformation);
        if (storage == nullptr) {
            return false;
        }
        auto* transfer = SDL_CreateGPUTransferBuffer(device_, &transferInformation);
        if (transfer == nullptr) {
            SDL_ReleaseGPUBuffer(device_, storage);
            return false;
        }
        if (transfer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, transfer_);
        }
        if (chunks_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, chunks_);
        }
        chunks_ = storage;
        transfer_ = transfer;
        chunkCapacityBytes_ = capacity;
    }
    void* memory = SDL_MapGPUTransferBuffer(device_, transfer_, true);
    if (memory == nullptr) {
        return false;
    }
    std::memcpy(memory, regionalGeometry_.drawWords.data(), byteCount);
    SDL_UnmapGPUTransferBuffer(device_, transfer_);
    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation source{transfer_, 0U};
    const SDL_GPUBufferRegion destination{chunks_, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, true);
    SDL_EndGPUCopyPass(copyPass);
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
                               &explorer);
    const auto viewUp = glm::cross(view.right, view.look);
    const glm::dvec3 sun(skyLayout.sunDirectionAndIrradianceScale);
    const glm::vec3 localSun(
        glm::dvec3{glm::dot(sun, explorer.east), glm::dot(sun, explorer.up), glm::dot(sun, explorer.south)});
    const float farPlaneMeters = 4.0f * static_cast<float>(outerSurfaceChartExtentMeters);
    const auto projection =
        engine::camera::computeReversedZProjectionMatrix(verticalFieldOfView, aspectRatio, 0.06f, farPlaneMeters);
    const glm::dvec3 localObserverFromCenter = view.eyeMeters + glm::dvec3{0.0, radiusMeters, 0.0};
    const float solarAngularRadiusRadians = std::asin(std::clamp(skyLayout.solarDiscAndEclipseModes.x, 0.0f, 1.0f));

    PlanetSurfaceUniforms surface{
        .viewProjection = projection * glm::lookAt(glm::vec3{0.0f}, glm::vec3(view.look), glm::vec3(viewUp)),
        .eyeMetersAndRadius = {glm::vec3(view.eyeMeters), static_cast<float>(radiusMeters)},
        .localSunAndCellsPerSide = {localSun, static_cast<float>(cellsPerSurfaceChunkSide)},
        .solarIrradianceAndLightingOptions =
            {
                skyLayout.sunDirectionAndIrradianceScale.w,
                options.daylightEnabled ? 1.0f : 0.0f,
                options.surfaceAtmosphericPressureScale,
                options.atmosphericScaleHeightMeters,
            },
        .localObserverAndSolarRadiusRadians = {glm::vec3(localObserverFromCenter), solarAngularRadiusRadians},
        .surfaceGrid = {explorer.surfaceGridOriginCells, static_cast<std::uint32_t>(surfaceCellsPerMeter), 0U},
    };
    if (skyLayout.eclipseGeometry.sunCenterAndRadius.w > 0.0f) {
        const auto localSphere = [&explorer](glm::vec4 worldSphere) {
            const glm::dvec3 point(worldSphere);
            return glm::vec4(glm::dvec4{glm::dot(point, explorer.east), glm::dot(point, explorer.up),
                                        glm::dot(point, explorer.south), worldSphere.w});
        };
        surface.localEclipseGeometry = {localSphere(skyLayout.eclipseGeometry.sunCenterAndRadius),
                                        localSphere(skyLayout.eclipseGeometry.moonCenterAndRadius)};
    }
    surface.regionalGeometry.y = skyLayout.solarDiscAndEclipseModes.w > 0.5f ? 1U : 0U;
    surface.voxelGridVisible = options.showVoxelGrid ? 1U : 0U;
    const SurfaceFlashlightBeam flashlightBeam = readSurfaceFlashlightBeam(options.flashlightMode);
    const glm::vec3 flashlightOriginOffset = glm::vec3(view.right * 0.16 - viewUp * 0.14);
    surface.flashlightOriginOffsetAndRangeMeters = {flashlightOriginOffset, flashlightBeam.rangeMeters};
    surface.flashlightDirectionAndPower = {glm::vec3(view.look), flashlightBeam.power};
    surface.flashlightConeAndReferenceDistance = {
        flashlightBeam.innerCosine,
        flashlightBeam.outerCosine,
        flashlightBeam.referenceDistanceMeters,
        0.0f,
    };

    const bool needsGeometryUpload = assembleCachedRegionalGeometry(surface, explorer, radiusMeters, relief);
    const auto gpuEncodeStarted = std::chrono::steady_clock::now();
    if (needsGeometryUpload && !uploadSurfaceGeometry(commands)) {
        return false;
    }

    const glm::dvec3 worldObserverPositionMeters = surfaceDirectionToWorld(explorer, localObserverFromCenter);
    const PlanetSurfaceSkyUniforms sky{
        .worldLookAndExposure = {glm::vec3(surfaceDirectionToWorld(explorer, view.look)), 0.94f},
        .worldRight = {glm::vec3(surfaceDirectionToWorld(explorer, view.right)) * tangentHalfAngle * aspectRatio, 0.0f},
        .worldUp = {glm::vec3(surfaceDirectionToWorld(explorer, viewUp)) * tangentHalfAngle, 0.0f},
        .observerPositionMeters = {glm::vec3(worldObserverPositionMeters), 0.0f},
        .atmosphericShellParameters =
            {
                options.surfaceAtmosphericPressureScale,
                options.atmosphericScaleHeightMeters,
                static_cast<float>(radiusMeters),
                0.0f,
            },
        .layout = skyLayout,
    };

    const SDL_GPUColorTargetInfo color{
        .texture = colorTarget,
        .clear_color = {0.010f, 0.012f, 0.018f, 1.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    const SDL_GPUDepthStencilTargetInfo depth{
        .texture = depthTarget,
        .clear_depth = 0.0f,
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_DONT_CARE,
        .stencil_load_op = SDL_GPU_LOADOP_DONT_CARE,
        .stencil_store_op = SDL_GPU_STOREOP_DONT_CARE,
    };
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

    if (!regionalGeometry_.drawWords.empty()) {
        SDL_BindGPUGraphicsPipeline(pass, surfacePipeline_);
        SDL_BindGPUVertexStorageBuffers(pass, 0U, &chunks_, 1U);
        const SDL_GPUBufferBinding indexBinding{indices_, 0U};
        SDL_BindGPUIndexBuffer(pass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
        const auto uploadSurfaceUniforms = [&] {
            SDL_PushGPUVertexUniformData(commands, 0U, &surface, sizeof(surface));
            SDL_PushGPUFragmentUniformData(commands, 0U, &surface, sizeof(surface));
        };
        if (regionalGeometry_.chunkCount != 0U) {
            uploadSurfaceUniforms();
            SDL_DrawGPUIndexedPrimitives(pass, surfaceIndicesCount, regionalGeometry_.chunkCount, 0U, 0, 0U);
        }
        if (regionalGeometry_.transitionChunkCount != 0U) {
            surface.surfaceGrid.w = 4U;
            uploadSurfaceUniforms();
            SDL_DrawGPUPrimitives(pass, transitionVertexCount, regionalGeometry_.transitionChunkCount, 0U, 0U);
        }
        if (regionalGeometry_.mixedChunkCount != 0U) {
            surface.surfaceGrid.w = 3U;
            uploadSurfaceUniforms();
            SDL_DrawGPUPrimitives(pass, transitionVertexCount, regionalGeometry_.mixedChunkCount, 0U, 0U);
        }
        if (regionalGeometry_.gapCount != 0U) {
            surface.surfaceGrid.w = 1U;
            uploadSurfaceUniforms();
            SDL_DrawGPUPrimitives(pass, 24U, regionalGeometry_.gapCount, 0U, 0U);
        }
        if (regionalGeometry_.wallCount != 0U) {
            surface.surfaceGrid.w = 2U;
            uploadSurfaceUniforms();
            SDL_DrawGPUPrimitives(pass, 6U, regionalGeometry_.wallCount, 0U, 0U);
        }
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
