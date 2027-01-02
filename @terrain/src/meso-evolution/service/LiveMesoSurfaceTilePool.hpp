#pragma once

#include "async-readback/schema/AsyncGpuReadbackRingTelemetry.hpp"
#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/schema/LiveMesoCachedTileSlotCold.hpp"
#include "meso-evolution/schema/LiveMesoCachedTileSlotHot.hpp"
#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"
#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"
#include "meso-evolution/schema/PlanetaryMesoSeedGrid.hpp"
#include "meso-evolution/schema/PlanetaryMesoTileKey.hpp"
#include "meso-evolution/service/MesoSurfaceEvolutionPipeline.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-inspection/schema/LiveMesoInspectionSample.hpp"
#include "surface-inspection/schema/LiveMesoInspectionSampler.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::terrain::meso_evolution {

struct LiveMesoTilePoolFrameResult {
    bool active = false;
    bool poolChangedThisFrame = false;
    bool localObserverTileBakedThisFrame = false;
    bool anyReadbackHarvestedThisFrame = false;
    bool localObserverReadbackHarvestedThisFrame = false;
    std::uint32_t bakedTileCountThisFrame = 0U;
};

// Lazily initialized 2x2 (4-layer) world-locked GPU Texture2DArray tile cache running the 11-operator
// MesoSurfaceEvolutionPipeline over the live planetary surface (20 km x 20 km active window, 10 km inner tiles with
// 1,024 m overlap halos, 512 m C^1 cross-tile blend, progressive 1-tile/frame streaming, async 64x64 CPU height
// readback, and GPU ColumnContextClipmap in-place compositing).
class LiveMesoSurfaceTilePool final {
  public:
    LiveMesoSurfaceTilePool() = default;
    ~LiveMesoSurfaceTilePool();

    LiveMesoSurfaceTilePool(const LiveMesoSurfaceTilePool&) = delete;
    LiveMesoSurfaceTilePool& operator=(const LiveMesoSurfaceTilePool&) = delete;

    [[nodiscard]] bool initialize(SDL_GPUDevice* gpuDevice, std::string& errorMessageOut,
                                  AcquireComputePipelineCallback acquireComputePipeline = nullptr,
                                  void* acquireComputePipelineContext = nullptr);
    void shutdown() noexcept;
    void invalidateAllTiles() noexcept;

    [[nodiscard]] LiveMesoTilePoolFrameResult updateAndBakeFrame(
        SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer,
        const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters, bool allowProgressiveStreaming,
        core::WorkQueue* workQueue = nullptr, bool deferTileBakeThisFrame = false);

    [[nodiscard]] bool recordApplyToClipmap(SDL_GPUCommandBuffer* commandBuffer,
                                            const sparseSdf::SparseSdfGridUniforms& gridUniforms,
                                            SDL_GPUBuffer* columnContextClipmapBuffer,
                                            std::span<const std::uint32_t> dirtyCellBitmaskWords);

    void finishSubmission(bool wasSubmitted) noexcept;
    void pollCompletedReadbacks() noexcept;

    [[nodiscard]] LiveMesoSurfaceTilePoolBindings bindings() const noexcept;

    [[nodiscard]] bool hasInFlightReadbacks() const noexcept {
        for (const AsyncReadbackRingSlotHot& ringHotSlot : readbackRingHotSlots_) {
            if (ringHotSlot.inFlight) {
                return true;
            }
        }
        return false;
    }

    [[nodiscard]] asyncReadback::AsyncGpuReadbackRingTelemetry readbackTelemetry() const noexcept {
        return readbackTelemetry_;
    }

    [[nodiscard]] bool hasPendingProgressiveTiles() const noexcept {
        if (!active_) {
            return false;
        }
        if (pendingTileCount_ > 0U || hasInFlightReadbacks()) {
            return true;
        }
        for (const LiveMesoCachedTileSlotHot& hotSlot : hotSlots_) {
            if (hotSlot.valid && (hotSlot.pendingDownload || hotSlot.bakedInCurrentUnsubmittedFrame)) {
                return true;
            }
        }
        return false;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return allocatedGpuBytes_;
    }

    // Queries the harvested 64x64 signed Meso ground heightfield & pure evolution delta (evolved - seed) for Band A
    // brick vertical envelopes and Jolt collision bubble centering.
    [[nodiscard]] bool sampleGroundElevationMeters(double chartEastMeters, double chartSouthMeters,
                                                   double& elevationMetersOut) const noexcept;
    [[nodiscard]] bool sampleGroundElevationDeltaMeters(double chartEastMeters, double chartSouthMeters,
                                                        double& elevationDeltaMetersOut) const noexcept;
    [[nodiscard]] bool sampleGroundElevationDeltaAtDirectionMeters(const glm::dvec3& unitDirection,
                                                                   double& elevationDeltaMetersOut) const noexcept;
    [[nodiscard]] bool queryGroundElevationDeltaEnvelopeMeters(double minimumEastMeters, double maximumEastMeters,
                                                               double minimumSouthMeters, double maximumSouthMeters,
                                                               double& minimumDeltaMetersOut,
                                                               double& maximumDeltaMetersOut) const noexcept;

    // Pure read-only surface inspection query over the resident 2x2 tile cache (zero GPU mutation).
    [[nodiscard]] bool inspectPoint(double chartEastMeters, double chartSouthMeters,
                                    engine::surfaceInspection::LiveMesoInspectionSample& sampleOut) const;
    [[nodiscard]] engine::surfaceInspection::LiveMesoInspectionSampler makeInspectionSampler() const noexcept;

  private:
    struct PendingTileReadbackEntry {
        std::uint32_t tileSlotIndex = 0U;
        std::uint64_t expectedGeneration = 0U;
    };

    struct AsyncReadbackRingSlotHot {
        SDL_GPUFence* pendingFence = nullptr;
        bool inFlight = false;
    };

    struct AsyncReadbackRingSlotCold {
        SDL_GPUTransferBuffer* downloadTransferBuffer = nullptr;
        std::array<PendingTileReadbackEntry, liveMesoTileSlotCount> entries{};
        std::uint32_t entryCount = 0U;
    };

    static_assert(sizeof(AsyncReadbackRingSlotHot) == 16U);

    [[nodiscard]] bool ensurePlanetaryGpuResourcesInitialized() noexcept;
    [[nodiscard]] bool ensureBakeScratchTexturesAllocated();
    void releaseIdleBakeScratchTextures() noexcept;
    void refreshAllocatedGpuBytes() noexcept;
    void harvestReadbackRingSlot(std::uint32_t ringSlotIndex) noexcept;
    void refreshReadbackInFlightTelemetry() noexcept;
    void seedCpuElevationCacheFromGrid(LiveMesoCachedTileSlotHot& hotSlot, LiveMesoCachedTileSlotCold& coldSlot,
                                       const PlanetaryMesoSeedGrid& seedGrid) const noexcept;
    [[nodiscard]] bool sampleCpuEnvelopeChannel(double chartEastMeters, double chartSouthMeters, int channelIndex,
                                                double& valueOut) const noexcept;
    [[nodiscard]] bool uploadAndBakeTileIntoSlot(SDL_GPUCommandBuffer* commandBuffer, std::uint32_t slotIndex,
                                                 const PlanetaryMesoSeedGrid& seedGrid,
                                                 const MesoEvolutionRecipe& recipe);
    [[nodiscard]] std::uint32_t selectEvictionSlot(const struct LiveMesoTileWindowPlan& windowPlan) const noexcept;
    void refreshUniforms() noexcept;

    SDL_GPUDevice* gpuDevice_ = nullptr;
    AcquireComputePipelineCallback acquireComputePipeline_ = nullptr;
    void* acquireComputePipelineContext_ = nullptr;
    bool ownsComputePipelines_ = true;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;

    // Tiny 1x1x4 fallback arrays so bindings are never null even before planetary resources allocate.
    SDL_GPUTexture* fallbackElevationDeltaArray_ = nullptr;
    SDL_GPUTexture* fallbackWaterArray_ = nullptr;
    SDL_GPUTexture* fallbackPrimaryMasksArray_ = nullptr;
    SDL_GPUTexture* fallbackSecondaryMasksArray_ = nullptr;
    SDL_GPUTexture* fallbackTertiaryMasksArray_ = nullptr;

    // Lazily allocated planetary GPU compute pipelines and 2x2 tile cache arrays.
    MesoSurfaceEvolutionPipeline evolutionPipeline_{};
    SDL_GPUComputePipeline* upsampleSeedPipeline_ = nullptr;
    SDL_GPUComputePipeline* finalizeSlotPipeline_ = nullptr;
    SDL_GPUComputePipeline* applyToClipmapPipeline_ = nullptr;

    SDL_GPUTexture* elevationDeltaMetersArray_ = nullptr;
    SDL_GPUTexture* waterSurfaceElevationArray_ = nullptr;
    SDL_GPUTexture* primaryPhysicalMasksArray_ = nullptr;
    SDL_GPUTexture* secondaryPhysicalMasksArray_ = nullptr;
    SDL_GPUTexture* tertiaryPhysicalMasksArray_ = nullptr;

    SDL_GPUTexture* seedElevation128Texture_ = nullptr;
    SDL_GPUTexture* seedMasks128Texture_ = nullptr;
    SDL_GPUTexture* upsampledSeedElevationTexture_ = nullptr;
    SDL_GPUTexture* upsampledSeedMasksTexture_ = nullptr;
    SDL_GPUTransferBuffer* seedUploadTransferBuffer_ = nullptr;

    SDL_GPUBuffer* dirtyClipmapBitmaskGpuBuffer_ = nullptr;
    SDL_GPUTransferBuffer* dirtyClipmapBitmaskTransferBuffer_ = nullptr;

    // Compact cache-line-aligned hot slot arrays traversed on every frame (224 B + 48 B = 3 cache lines total).
    alignas(engine::concurrency::cacheLineAlignmentBytes)
        std::array<LiveMesoCachedTileSlotHot, liveMesoTileSlotCount> hotSlots_{};
    alignas(engine::concurrency::cacheLineAlignmentBytes)
        std::array<AsyncReadbackRingSlotHot, liveMesoAsyncReadbackRingSlotCount> readbackRingHotSlots_{};

    std::uint32_t nextReadbackRingSlotIndex_ = 0U;
    asyncReadback::AsyncGpuReadbackRingTelemetry readbackTelemetry_{};
    std::array<std::uint32_t, liveMesoTileSlotCount> activeQuadrantSlotIndices_{0xFFFFFFFFU, 0xFFFFFFFFU, 0xFFFFFFFFU,
                                                                                0xFFFFFFFFU};
    std::int32_t activeSplitEastIndex_ = 0;
    std::int32_t activeSplitSouthIndex_ = 0;
    std::uint64_t frameCounter_ = 0U;
    std::size_t residentPoolGpuBytes_ = 0U;
    std::size_t bakeScratchGpuBytes_ = 0U;
    std::size_t allocatedGpuBytes_ = 0U;
    std::uint32_t pendingTileCount_ = 0U;
    std::uint32_t bakedTileCountThisFrame_ = 0U;
    std::uint32_t harvestedReadbackSlotMaskSinceUpdate_ = 0U;
    double lastBakeMilliseconds_ = 0.0;
    glm::dvec3 activeChartUp_{0.0, 1.0, 0.0};
    glm::dvec3 activeChartEast_{1.0, 0.0, 0.0};
    glm::dvec3 activeChartSouth_{0.0, 0.0, 1.0};
    double activePlanetRadiusMeters_ = 0.0;
    MesoTilePoolUniforms cachedUniforms_{};
    bool initialized_ = false;
    bool planetaryResourcesAllocated_ = false;
    bool bakeScratchTexturesAllocated_ = false;
    bool active_ = false;
    bool hasActiveChartFrame_ = false;

    // Cold per-tile payloads (264+ KiB recipes, physical summaries, GPU readback buffers, 64x64 envelopes) and cold
    // async ring transfer metadata kept strictly out-of-line from hot per-frame scans.
    std::array<LiveMesoCachedTileSlotCold, liveMesoTileSlotCount> coldSlots_{};
    std::array<AsyncReadbackRingSlotCold, liveMesoAsyncReadbackRingSlotCount> readbackRingColdSlots_{};
};

} // namespace derivean::terrain::meso_evolution
