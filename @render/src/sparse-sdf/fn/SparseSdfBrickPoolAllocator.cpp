// Cohesive 4-ring toroidal brick pool allocator and 3-frame slot quarantine manager (273 lines): performs
// coarse-to-fine surface envelope pre-culling, manages reusable 51,200-slot pool allocations, and emits indirection &
// bake queues.
#include "sparse-sdf/fn/SparseSdfBrickPoolAllocator.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::render::sparseSdf {
namespace {

[[nodiscard]] std::uint32_t wrapRingCoordinate(std::int32_t coordinate, std::uint32_t dimension) noexcept {
    const auto signedDimension = static_cast<std::int32_t>(dimension);
    std::int32_t wrapped = coordinate % signedDimension;
    if (wrapped < 0) {
        wrapped += signedDimension;
    }
    return static_cast<std::uint32_t>(wrapped);
}

[[nodiscard]] std::uint32_t computeWrappedFlatIndex(std::uint32_t wrappedX, std::uint32_t wrappedY,
                                                    std::uint32_t wrappedZ, std::uint32_t horizontalDimension,
                                                    std::uint32_t verticalDimension) noexcept {
    return (wrappedZ * verticalDimension + wrappedY) * horizontalDimension + wrappedX;
}

} // namespace

SparseSdfBrickPoolAllocator::SparseSdfBrickPoolAllocator() {
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfRingCount; ++ringIndex) {
        const auto& configuration = sparseSdfRingConfigurations[ringIndex];
        auto& ring = rings_[ringIndex];
        ring.dimHorizontal = configuration.gridDimensionHorizontal;
        ring.dimVertical = configuration.gridDimensionVertical;
        ring.brickEdgeMeters = configuration.brickEdgeMeters;
        const std::size_t cellCount =
            static_cast<std::size_t>(ring.dimHorizontal) * ring.dimVertical * ring.dimHorizontal;
        ring.slotByWrappedIndex.assign(cellCount, sparseSdfBrickEmptyAirSentinel);
        ring.coordByWrappedIndex.assign(cellCount, glm::ivec3{0, 0, 0});
        ring.populatedByWrappedIndex.assign(cellCount, 0U);
    }
    reset();
}

void SparseSdfBrickPoolAllocator::reset() noexcept {
    freeSlotIndices_.resize(sparseSdfTotalBrickSlotCapacity);
    for (std::uint32_t index = 0U; index < sparseSdfTotalBrickSlotCapacity; ++index) {
        freeSlotIndices_[index] = (sparseSdfTotalBrickSlotCapacity - 1U) - index;
    }
    for (auto& bucket : quarantineBuckets_) {
        bucket.clear();
    }
    quarantineReleaseFrames_.fill(0U);
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfRingCount; ++ringIndex) {
        auto& ring = rings_[ringIndex];
        std::fill(ring.slotByWrappedIndex.begin(), ring.slotByWrappedIndex.end(), sparseSdfBrickEmptyAirSentinel);
        std::fill(ring.populatedByWrappedIndex.begin(), ring.populatedByWrappedIndex.end(), 0U);
        ringOrigins_[ringIndex] = glm::ivec3{0, 0, 0};
        ringInitialized_[ringIndex] = false;
    }
    activeAllocatedSlotCount_ = 0U;
    hasPendingProgressiveBricks_ = false;
    warmedUp_ = false;
}

void SparseSdfBrickPoolAllocator::releaseMaturedQuarantineSlots(std::uint64_t currentFrameNumber) {
    for (std::size_t bucketIndex = 0U; bucketIndex < quarantineBuckets_.size(); ++bucketIndex) {
        if (!quarantineBuckets_[bucketIndex].empty() && currentFrameNumber >= quarantineReleaseFrames_[bucketIndex]) {
            freeSlotIndices_.insert(freeSlotIndices_.end(), quarantineBuckets_[bucketIndex].begin(),
                                    quarantineBuckets_[bucketIndex].end());
            quarantineBuckets_[bucketIndex].clear();
            quarantineReleaseFrames_[bucketIndex] = 0U;
        }
    }
}

void SparseSdfBrickPoolAllocator::quarantineSlot(std::uint32_t slotIndex, std::uint64_t currentFrameNumber) {
    if (slotIndex >= sparseSdfTotalBrickSlotCapacity) {
        return;
    }
    if (activeAllocatedSlotCount_ > 0U) {
        --activeAllocatedSlotCount_;
    }
    const std::size_t bucketIndex = static_cast<std::size_t>(currentFrameNumber % quarantineBuckets_.size());
    quarantineBuckets_[bucketIndex].push_back(slotIndex);
    quarantineReleaseFrames_[bucketIndex] =
        std::max(quarantineReleaseFrames_[bucketIndex], currentFrameNumber + sparseSdfSlotEvictionQuarantineFrames);
}

void SparseSdfBrickPoolAllocator::planFrameBrickStreaming(
    glm::vec3 observerChartMeters, float groundElevationUnderObserverMeters,
    const ColumnContextClipmapUpdater& clipmapUpdater, std::uint64_t currentFrameNumber, bool forceFullRebuild,
    bool allowProgressiveStreaming, std::vector<SparseSdfIndirectionUpdate>& indirectionUpdatesOut,
    std::vector<SparseSdfBrickBakeJob>& bakeJobsOut) {
    indirectionUpdatesOut.clear();
    bakeJobsOut.clear();
    hasPendingProgressiveBricks_ = false;

    if (forceFullRebuild) {
        // Evict all currently allocated bricks into the 3-frame quarantine so we never overwrite in-flight GPU slots.
        for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfRingCount; ++ringIndex) {
            auto& ring = rings_[ringIndex];
            for (std::size_t cellIndex = 0U; cellIndex < ring.slotByWrappedIndex.size(); ++cellIndex) {
                if (ring.slotByWrappedIndex[cellIndex] < sparseSdfTotalBrickSlotCapacity) {
                    quarantineSlot(ring.slotByWrappedIndex[cellIndex], currentFrameNumber);
                }
                ring.slotByWrappedIndex[cellIndex] = sparseSdfBrickEmptyAirSentinel;
                ring.populatedByWrappedIndex[cellIndex] = 0U;
            }
            ringInitialized_[ringIndex] = false;
        }
        warmedUp_ = false;
    }

    releaseMaturedQuarantineSlots(currentFrameNumber);
    const std::uint32_t bakeBudget = allowProgressiveStreaming ? sparseSdfProgressiveBrickBakeBudgetPerFrame
                                                               : std::numeric_limits<std::uint32_t>::max();
    std::uint32_t scheduledBakes = 0U;

    // Allocate COARSE-TO-FINE (Ring 3 -> 2 -> 1 -> 0) so the entire 0..150 m Band A envelope always has 100% resident
    // SDF coverage even under tight progressive streaming budgets, and inner rings seamlessly fall through via
    // sparseSdfBrickFallbackCoarserSentinel when deferred or saturated (NEVER leaving an unwritten 0 = slot 0 texel!).
    for (std::int32_t ringSigned = static_cast<std::int32_t>(sparseSdfRingCount) - 1; ringSigned >= 0; --ringSigned) {
        const auto ringIndex = static_cast<std::uint32_t>(ringSigned);
        auto& ring = rings_[ringIndex];
        const float brickEdge = ring.brickEdgeMeters;
        const float voxelSize = brickEdge * 0.125f;
        const float halfHeightMeters = 0.5f * static_cast<float>(ring.dimVertical) * brickEdge;
        // Center Ring 3 around the observer (slightly biased toward ground) so the 150 m sphere never exits vertically;
        // finer rings stay anchored near observer/ground so steep cliffs near the player have maximum resolution.
        const float verticalCenterMeters =
            ringIndex == (sparseSdfRingCount - 1U)
                ? (0.75f * observerChartMeters.y + 0.25f * groundElevationUnderObserverMeters)
                : std::clamp(observerChartMeters.y, groundElevationUnderObserverMeters - 0.45f * halfHeightMeters,
                             groundElevationUnderObserverMeters + 0.65f * halfHeightMeters);

        const glm::ivec3 targetOrigin{
            static_cast<std::int32_t>(std::floor(observerChartMeters.x / brickEdge)) -
                static_cast<std::int32_t>(ring.dimHorizontal / 2U),
            static_cast<std::int32_t>(std::floor(verticalCenterMeters / brickEdge)) -
                static_cast<std::int32_t>(ring.dimVertical / 2U),
            static_cast<std::int32_t>(std::floor(observerChartMeters.z / brickEdge)) -
                static_cast<std::int32_t>(ring.dimHorizontal / 2U),
        };
        const bool ringMoved = !ringInitialized_[ringIndex] || targetOrigin != ringOrigins_[ringIndex];
        ringOrigins_[ringIndex] = targetOrigin;
        ringInitialized_[ringIndex] = true;

        const std::uint32_t zSliceOffset = ringIndex * sparseSdfIndirectionZSliceStride;
        const std::uint32_t deferredFallbackSentinel = ringIndex + 1U < sparseSdfRingCount
                                                           ? sparseSdfBrickFallbackCoarserSentinel
                                                           : sparseSdfBrickEmptyAirSentinel;
        for (std::uint32_t localIndexZ = 0U; localIndexZ < ring.dimHorizontal; ++localIndexZ) {
            const std::int32_t brickIndexZ = targetOrigin.z + static_cast<std::int32_t>(localIndexZ);
            const std::uint32_t wrappedZ = wrapRingCoordinate(brickIndexZ, ring.dimHorizontal);
            const float southMin = static_cast<float>(brickIndexZ) * brickEdge;
            const float southMax = southMin + brickEdge;
            for (std::uint32_t localIndexX = 0U; localIndexX < ring.dimHorizontal; ++localIndexX) {
                const std::int32_t brickIndexX = targetOrigin.x + static_cast<std::int32_t>(localIndexX);
                const std::uint32_t wrappedX = wrapRingCoordinate(brickIndexX, ring.dimHorizontal);
                const float eastMin = static_cast<float>(brickIndexX) * brickEdge;
                const float eastMax = eastMin + brickEdge;

                // Evaluate coarse 2D height + upward/downward overhang envelope ONCE per vertical brick column!
                float minimumElevationMeters = 0.0f;
                float maximumElevationMeters = 0.0f;
                float upwardMargin = 2.0f;
                float downwardMargin = 2.0f;
                bool columnEnvelopeEvaluated = false;

                for (std::uint32_t localIndexY = 0U; localIndexY < ring.dimVertical; ++localIndexY) {
                    const std::int32_t brickIndexY = targetOrigin.y + static_cast<std::int32_t>(localIndexY);
                    const std::uint32_t wrappedY = wrapRingCoordinate(brickIndexY, ring.dimVertical);
                    const std::uint32_t wrappedFlatIndex =
                        computeWrappedFlatIndex(wrappedX, wrappedY, wrappedZ, ring.dimHorizontal, ring.dimVertical);
                    const glm::ivec3 brickCoordinate{brickIndexX, brickIndexY, brickIndexZ};
                    if (!ringMoved && ring.populatedByWrappedIndex[wrappedFlatIndex] != 0U &&
                        ring.coordByWrappedIndex[wrappedFlatIndex] == brickCoordinate) {
                        continue;
                    }
                    if (ring.populatedByWrappedIndex[wrappedFlatIndex] != 0U &&
                        ring.coordByWrappedIndex[wrappedFlatIndex] == brickCoordinate) {
                        continue;
                    }

                    if (!columnEnvelopeEvaluated) {
                        clipmapUpdater.queryElevationEnvelopeMeters(eastMin, eastMax, southMin, southMax,
                                                                    minimumElevationMeters, maximumElevationMeters,
                                                                    upwardMargin, downwardMargin);
                        columnEnvelopeEvaluated = true;
                    }
                    const float brickMinimumY = static_cast<float>(brickIndexY) * brickEdge;
                    const float brickMaximumY = brickMinimumY + brickEdge;
                    const float upwardPadding = upwardMargin + 1.5f * voxelSize + 0.5f * brickEdge;
                    const float downwardPadding = downwardMargin + 1.5f * voxelSize + 0.5f * brickEdge;

                    const std::uint32_t previousSlot = ring.slotByWrappedIndex[wrappedFlatIndex];
                    if (brickMinimumY > maximumElevationMeters + upwardPadding) {
                        // Coarse pre-pass surface cull: pure empty air brick -> 0 pool slots allocated!
                        if (previousSlot < sparseSdfTotalBrickSlotCapacity) {
                            quarantineSlot(previousSlot, currentFrameNumber);
                        }
                        ring.slotByWrappedIndex[wrappedFlatIndex] = sparseSdfBrickEmptyAirSentinel;
                        ring.coordByWrappedIndex[wrappedFlatIndex] = brickCoordinate;
                        ring.populatedByWrappedIndex[wrappedFlatIndex] = 1U;
                        indirectionUpdatesOut.push_back(SparseSdfIndirectionUpdate{
                            .texelCoordAndValue = {wrappedX, wrappedY, wrappedZ + zSliceOffset,
                                                   sparseSdfBrickEmptyAirSentinel},
                        });
                        continue;
                    }
                    if (brickMaximumY < minimumElevationMeters - downwardPadding) {
                        // Coarse pre-pass surface cull: deep solid bedrock brick -> 0 pool slots allocated!
                        if (previousSlot < sparseSdfTotalBrickSlotCapacity) {
                            quarantineSlot(previousSlot, currentFrameNumber);
                        }
                        ring.slotByWrappedIndex[wrappedFlatIndex] = sparseSdfBrickSolidInteriorSentinel;
                        ring.coordByWrappedIndex[wrappedFlatIndex] = brickCoordinate;
                        ring.populatedByWrappedIndex[wrappedFlatIndex] = 1U;
                        indirectionUpdatesOut.push_back(SparseSdfIndirectionUpdate{
                            .texelCoordAndValue = {wrappedX, wrappedY, wrappedZ + zSliceOffset,
                                                   sparseSdfBrickSolidInteriorSentinel},
                        });
                        continue;
                    }

                    // Surface-straddling brick: defer if progressive bake budget reached or pool temporarily saturated.
                    // ALWAYS write fallback sentinel to indirectionClipmapTexture so unwritten GPU texels NEVER read
                    // as Slot 0!
                    if (scheduledBakes >= bakeBudget || freeSlotIndices_.empty()) {
                        hasPendingProgressiveBricks_ = true;
                        if (previousSlot < sparseSdfTotalBrickSlotCapacity) {
                            quarantineSlot(previousSlot, currentFrameNumber);
                        }
                        ring.slotByWrappedIndex[wrappedFlatIndex] = deferredFallbackSentinel;
                        ring.populatedByWrappedIndex[wrappedFlatIndex] = 0U;
                        indirectionUpdatesOut.push_back(SparseSdfIndirectionUpdate{
                            .texelCoordAndValue = {wrappedX, wrappedY, wrappedZ + zSliceOffset,
                                                   deferredFallbackSentinel},
                        });
                        continue;
                    }

                    if (previousSlot < sparseSdfTotalBrickSlotCapacity) {
                        quarantineSlot(previousSlot, currentFrameNumber);
                    }
                    const std::uint32_t allocatedSlot = freeSlotIndices_.back();
                    freeSlotIndices_.pop_back();
                    ++activeAllocatedSlotCount_;
                    ++scheduledBakes;

                    ring.slotByWrappedIndex[wrappedFlatIndex] = allocatedSlot;
                    ring.coordByWrappedIndex[wrappedFlatIndex] = brickCoordinate;
                    ring.populatedByWrappedIndex[wrappedFlatIndex] = 1U;
                    indirectionUpdatesOut.push_back(SparseSdfIndirectionUpdate{
                        .texelCoordAndValue = {wrappedX, wrappedY, wrappedZ + zSliceOffset, allocatedSlot},
                    });
                    bakeJobsOut.push_back(SparseSdfBrickBakeJob{
                        .brickOriginAndRing = {brickIndexX, brickIndexY, brickIndexZ,
                                               static_cast<std::int32_t>(ringIndex)},
                        .atlasSlotAndFlags = {allocatedSlot, ring.dimHorizontal, ring.dimVertical, zSliceOffset},
                    });
                }
            }
        }
    }
    if (!hasPendingProgressiveBricks_) {
        warmedUp_ = true;
    }
}

} // namespace derivean::render::sparseSdf
