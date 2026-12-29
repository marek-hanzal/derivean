#pragma once

#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "three-band-terrain/fn/BuildBandCHorizonRingGeometry.hpp"
#include "three-band-terrain/fn/PlanVisibleBandBChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <span>
#include <thread>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

class AtmosphereLookupTextures;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;

// Owns Band C (65.5..262.1 km) asynchronous HorizonEnvelopePyramid + CurvedHorizonRingMesh builds, resident pyramid
// retention for sub-millisecond dynamic DayTime solar shadow refreshes, transactional GPU uploads, and aerial-
// perspective curved horizon rendering.
class HorizonEnvelopeRenderer {
  public:
    HorizonEnvelopeRenderer() = default;
    ~HorizonEnvelopeRenderer();
    HorizonEnvelopeRenderer(const HorizonEnvelopeRenderer&) = delete;
    HorizonEnvelopeRenderer& operator=(const HorizonEnvelopeRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareAndUploadFrame(SDL_GPUCommandBuffer* commandBuffer,
                                             std::span<const glm::vec4> candidateStaticChunks,
                                             const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                             const engine::surfaceExplorer::SurfaceRelief* relief,
                                             double planetRadiusMeters, const PlanetSurfaceUniforms& surfaceUniforms,
                                             core::WorkQueue* workQueue, bool allowProgressiveStreaming,
                                             std::uint64_t landingGeneration,
                                             double gpuUploadBudgetMilliseconds = -1.0,
                                             double* recordedUploadMillisecondsOut = nullptr);

    void drawDepthPrepass(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                          const PlanetSurfaceUniforms& passUniforms) const noexcept;

    void drawOpaque(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                    const PlanetSurfaceUniforms& surfaceUniforms,
                    const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                    const MagmaCrustShaderUniforms& magmaCrustUniforms, const SurfaceLightingClipmap* surfaceClipmap,
                    const VolumetricCloudNoiseTextures* volumetricCloudNoise,
                    const AtmosphereLookupTextures* atmosphereLookupTextures, bool useLinearHdrPipeline) const noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] const CoveredThreeBandStaticChunkSet& coveredStaticChunkKeys() const noexcept {
        return coveredStaticChunkKeys_;
    }

    [[nodiscard]] bool hasDrawableRing() const noexcept {
        return activeState_.indexCount >= 3U && vertexStorageBuffer_ != nullptr && indexBuffer_ != nullptr;
    }

    [[nodiscard]] bool hasPendingBuild() const noexcept {
        return deferredGpuUploadPending_ ||
               (pendingAsyncBuild_ != nullptr && !pendingAsyncBuild_->completed.load(std::memory_order_acquire));
    }

    [[nodiscard]] glm::dvec2 activeRingCenterMeters() const noexcept {
        return activeState_.centerOriginChartMeters;
    }

    [[nodiscard]] double activeInnerHalfExtentMeters() const noexcept {
        return activeState_.innerHalfExtentMeters > 0.0 ? activeState_.innerHalfExtentMeters
                                                        : bandCAlignedInnerHalfExtentMeters;
    }

    [[nodiscard]] double activeOuterHalfExtentMeters() const noexcept {
        return activeState_.outerHalfExtentMeters > 0.0 ? activeState_.outerHalfExtentMeters
                                                        : bandCOuterHalfExtentMeters;
    }

    [[nodiscard]] std::size_t triangleCount() const noexcept {
        return static_cast<std::size_t>(activeState_.indexCount / 3U);
    }

    [[nodiscard]] double maximumRingElevationMeters() const noexcept {
        return activeState_.maximumRingElevationMeters;
    }

    [[nodiscard]] std::size_t lastUploadedGeometryBytes() const noexcept {
        return lastUploadedGeometryBytes_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return static_cast<std::size_t>(vertexCapacityBytes_) + static_cast<std::size_t>(indexCapacityBytes_);
    }

    [[nodiscard]] std::uint64_t completedPyramidBuildCount() const noexcept {
        return completedPyramidBuildCount_;
    }

    [[nodiscard]] std::uint64_t solarShadowRefreshCount() const noexcept {
        return solarShadowRefreshCount_;
    }

  private:
    struct HorizonRingSubmissionState {
        ThreeBandFrameIdentity identity{};
        glm::dvec2 centerOriginChartMeters{0.0, 0.0};
        double innerHalfExtentMeters = bandCAlignedInnerHalfExtentMeters;
        double outerHalfExtentMeters = bandCOuterHalfExtentMeters;
        glm::dvec3 solarDirectionChartUnit{0.0, 1.0, 0.0};
        double maximumRingElevationMeters = 0.0;
        std::uint32_t indexCount = 0U;
        bool bakedWithIncandescentLiveBolide = false;
        bool bakedWithIncandescentLiveSeismic = false;
    };

    struct AsyncHorizonBuildJob {
        ThreeBandFrameIdentity identity{};
        glm::dvec2 centerOriginChartMeters{0.0, 0.0};
        double innerHalfExtentMeters = bandCAlignedInnerHalfExtentMeters;
        double outerHalfExtentMeters = bandCOuterHalfExtentMeters;
        glm::dvec3 solarDirectionChartUnit{0.0, 1.0, 0.0};
        BuiltBandCHorizonRingPayload payload{};
        bool bakedWithIncandescentLiveBolide = false;
        bool bakedWithIncandescentLiveSeismic = false;
        std::atomic<bool> completed{false};
        std::jthread workerThread{};
    };

    void cancelPendingAsyncBuild() noexcept { pendingAsyncBuild_.reset(); }
    void refreshCoveredStaticChunkKeys(std::span<const glm::vec4> candidateStaticChunks) {
        collectBandCCoveredStaticChunkKeys(candidateStaticChunks, activeState_.centerOriginChartMeters,
                                           activeInnerHalfExtentMeters(), activeOuterHalfExtentMeters(),
                                           hasDrawableRing(), coveredStaticChunkKeys_);
    }
    [[nodiscard]] bool uploadResidentPayload(SDL_GPUCommandBuffer* commandBuffer,
                                             const ThreeBandFrameIdentity& identity, glm::dvec3 solarDirectionChartUnit,
                                             bool vertexBufferOnly, bool allowProgressiveStreaming,
                                             double gpuUploadBudgetMilliseconds,
                                             double* recordedUploadMillisecondsOut);

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrOpaquePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrOpaquePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* prepassDepthPipeline_ = nullptr;
    SDL_GPUBuffer* vertexStorageBuffer_ = nullptr;
    SDL_GPUBuffer* indexBuffer_ = nullptr;
    SDL_GPUTransferBuffer* uploadTransferBuffer_ = nullptr;
    std::uint32_t vertexCapacityBytes_ = 0U;
    std::uint32_t indexCapacityBytes_ = 0U;
    std::uint32_t uploadTransferCapacityBytes_ = 0U;
    HorizonRingSubmissionState committedState_{};
    HorizonRingSubmissionState activeState_{};
    BuiltBandCHorizonRingPayload residentPayload_{};
    ThreeBandFrameIdentity residentPayloadIdentity_{};
    glm::dvec3 residentSolarDirectionChartUnit_{0.0, 1.0, 0.0};
    bool residentBakedWithIncandescentLiveBolide_ = false;
    bool residentBakedWithIncandescentLiveSeismic_ = false;
    bool hasPendingUpload_ = false;
    bool pendingBufferMutation_ = false;
    bool deferredGpuUploadPending_ = false;
    std::uint64_t completedPyramidBuildCount_ = 0U;
    std::uint64_t solarShadowRefreshCount_ = 0U;
    std::size_t lastUploadedGeometryBytes_ = 0U;
    std::unique_ptr<AsyncHorizonBuildJob> pendingAsyncBuild_;
    CoveredThreeBandStaticChunkSet coveredStaticChunkKeys_;
};

} // namespace world
} // namespace derivean::render
