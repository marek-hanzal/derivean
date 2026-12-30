#include "sparse-sdf/fn/SparseSdfBrickPoolOperations.hpp"

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/QueryColumnContextClipmapEnvelope.hpp"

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

void resetSparseSdfBrickPool(SparseSdfBrickPoolState& poolState) {
    poolState.freeSlotIndices.resize(sparseSdfTotalBrickSlotCapacity);
    for (std::uint32_t index = 0U; index < sparseSdfTotalBrickSlotCapacity; ++index) {
        poolState.freeSlotIndices[index] = (sparseSdfTotalBrickSlotCapacity - 1U) - index;
    }
    for (auto& bucket : poolState.quarantineBuckets) {
        bucket.clear();
    }
    poolState.quarantineReleaseFrames.fill(0U);
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfRingCount; ++ringIndex) {
        const auto& configuration = sparseSdfRingConfigurations[ringIndex];
        auto& ring = poolState.rings[ringIndex];
        ring.horizontalDimension = configuration.gridDimensionHorizontal;
        ring.verticalDimension = configuration.gridDimensionVertical;
        ring.brickEdgeMeters = configuration.brickEdgeMeters;
        const std::size_t cellCount =
            static_cast<std::size_t>(ring.horizontalDimension) * ring.verticalDimension * ring.horizontalDimension;
        ring.slotByWrappedIndex.assign(cellCount, sparseSdfBrickEmptyAirSentinel);
        ring.coordinateByWrappedIndex.assign(cellCount, glm::ivec3{0, 0, 0});
        ring.populatedByWrappedIndex.assign(cellCount, 0U);
        poolState.ringOrigins[ringIndex] = glm::ivec3{0, 0, 0};
        poolState.ringInitialized[ringIndex] = false;
    }
    poolState.activeAllocatedSlotCount = 0U;
    poolState.hasPendingProgressiveBricks = false;
    poolState.warmedUp = false;
    poolState.initialized = true;
}

void planSparseSdfFrameBrickStreaming(SparseSdfBrickPoolState& poolState, glm::vec3 observerChartMeters,
                                      float groundElevationUnderObserverMeters,
                                      const ColumnContextClipmapState& clipmapState, std::uint64_t currentFrameNumber,
                                      bool forceFullRebuild, bool allowProgressiveStreaming,
                                      std::vector<SparseSdfIndirectionUpdate>& indirectionUpdatesOut,
                                      std::vector<SparseSdfBrickBakeJob>& bakeJobsOut) {
    if (!poolState.initialized) {
        resetSparseSdfBrickPool(poolState);
    }
    indirectionUpdatesOut.clear();
    bakeJobsOut.clear();
    poolState.hasPendingProgressiveBricks = false;

    if (forceFullRebuild) {
        // Evict all currently allocated bricks into the 3-frame quarantine so we never overwrite in-flight GPU slots.
        evictAllSparseSdfRingSlots(poolState, currentFrameNumber);
    }

    releaseMaturedSparseSdfQuarantineSlots(poolState, currentFrameNumber);
    const std::uint32_t bakeBudget = allowProgressiveStreaming ? sparseSdfProgressiveBrickBakeBudgetPerFrame
                                                               : std::numeric_limits<std::uint32_t>::max();
    std::uint32_t scheduledBakes = 0U;

    // Allocate COARSE-TO-FINE (Ring 3 -> 2 -> 1 -> 0) so the entire 0..150 m Band A envelope always has 100% resident
    // SDF coverage even under tight progressive streaming budgets, and inner rings seamlessly fall through via
    // sparseSdfBrickFallbackCoarserSentinel when deferred or saturated (NEVER leaving an unwritten 0 = slot 0 texel!).
    for (std::int32_t ringSigned = static_cast<std::int32_t>(sparseSdfRingCount) - 1; ringSigned >= 0; --ringSigned) {
        const auto ringIndex = static_cast<std::uint32_t>(ringSigned);
        auto& ring = poolState.rings[ringIndex];
        const float brickEdge = ring.brickEdgeMeters;
        const float voxelSize = brickEdge * 0.125f;
        const float halfHeightMeters = 0.5f * static_cast<float>(ring.verticalDimension) * brickEdge;
        // Keep all 4 Band A brick rings within vertical reach of the observer so abyssal seabeds (> 150 m below the
        // camera) never drag brick rings kilometers underwater where Band A raymarching cannot reach them.
        const float clampedGroundElevationMeters =
            std::clamp(groundElevationUnderObserverMeters, observerChartMeters.y - sparseSdfBandAOuterRadiusMeters,
                       observerChartMeters.y + sparseSdfBandAOuterRadiusMeters);
        const float verticalCenterMeters =
            ringIndex == (sparseSdfRingCount - 1U)
                ? (0.75f * observerChartMeters.y + 0.25f * clampedGroundElevationMeters)
                : std::clamp(observerChartMeters.y, clampedGroundElevationMeters - 0.45f * halfHeightMeters,
                             clampedGroundElevationMeters + 0.65f * halfHeightMeters);

        const glm::ivec3 targetOrigin{
            static_cast<std::int32_t>(std::floor(observerChartMeters.x / brickEdge)) -
                static_cast<std::int32_t>(ring.horizontalDimension / 2U),
            static_cast<std::int32_t>(std::floor(verticalCenterMeters / brickEdge)) -
                static_cast<std::int32_t>(ring.verticalDimension / 2U),
            static_cast<std::int32_t>(std::floor(observerChartMeters.z / brickEdge)) -
                static_cast<std::int32_t>(ring.horizontalDimension / 2U),
        };
        poolState.ringOrigins[ringIndex] = targetOrigin;
        poolState.ringInitialized[ringIndex] = true;

        const std::uint32_t zSliceOffset = ringIndex * sparseSdfIndirectionZSliceStride;
        const std::uint32_t deferredFallbackSentinel = ringIndex + 1U < sparseSdfRingCount
                                                           ? sparseSdfBrickFallbackCoarserSentinel
                                                           : sparseSdfBrickEmptyAirSentinel;
        for (std::uint32_t localIndexZ = 0U; localIndexZ < ring.horizontalDimension; ++localIndexZ) {
            const std::int32_t brickIndexZ = targetOrigin.z + static_cast<std::int32_t>(localIndexZ);
            const std::uint32_t wrappedZ = wrapRingCoordinate(brickIndexZ, ring.horizontalDimension);
            const float minimumSouth = static_cast<float>(brickIndexZ) * brickEdge;
            const float maximumSouth = minimumSouth + brickEdge;
            for (std::uint32_t localIndexX = 0U; localIndexX < ring.horizontalDimension; ++localIndexX) {
                const std::int32_t brickIndexX = targetOrigin.x + static_cast<std::int32_t>(localIndexX);
                const std::uint32_t wrappedX = wrapRingCoordinate(brickIndexX, ring.horizontalDimension);
                const float minimumEast = static_cast<float>(brickIndexX) * brickEdge;
                const float maximumEast = minimumEast + brickEdge;

                // Evaluate coarse 2D height + upward/downward overhang envelope ONCE per vertical brick column!
                float minimumElevationMeters = 0.0f;
                float maximumElevationMeters = 0.0f;
                float upwardMargin = 2.0f;
                float downwardMargin = 2.0f;
                bool columnEnvelopeEvaluated = false;

                for (std::uint32_t localIndexY = 0U; localIndexY < ring.verticalDimension; ++localIndexY) {
                    const std::int32_t brickIndexY = targetOrigin.y + static_cast<std::int32_t>(localIndexY);
                    const std::uint32_t wrappedY = wrapRingCoordinate(brickIndexY, ring.verticalDimension);
                    const std::uint32_t wrappedFlatIndex = computeWrappedFlatIndex(
                        wrappedX, wrappedY, wrappedZ, ring.horizontalDimension, ring.verticalDimension);
                    const glm::ivec3 brickCoordinate{brickIndexX, brickIndexY, brickIndexZ};
                    if (ring.populatedByWrappedIndex[wrappedFlatIndex] != 0U &&
                        ring.coordinateByWrappedIndex[wrappedFlatIndex] == brickCoordinate) {
                        continue;
                    }

                    if (!columnEnvelopeEvaluated) {
                        queryColumnContextElevationEnvelopeMeters(clipmapState, minimumEast, maximumEast, minimumSouth,
                                                                  maximumSouth, minimumElevationMeters,
                                                                  maximumElevationMeters, upwardMargin, downwardMargin);
                        columnEnvelopeEvaluated = true;
                    }
                    const float brickMinimumY = static_cast<float>(brickIndexY) * brickEdge;
                    const float brickMaximumY = brickMinimumY + brickEdge;
                    const float bandAVerticalReachMeters = sparseSdfBandAOuterRadiusMeters + brickEdge;
                    const bool outsideBandAVerticalReach =
                        brickMinimumY > observerChartMeters.y + bandAVerticalReachMeters ||
                        brickMaximumY < observerChartMeters.y - bandAVerticalReachMeters;
                    const float upwardPadding = upwardMargin + 1.5f * voxelSize + 0.5f * brickEdge;
                    const float downwardPadding = downwardMargin + 1.5f * voxelSize + 0.5f * brickEdge;

                    const std::uint32_t previousSlot = ring.slotByWrappedIndex[wrappedFlatIndex];
                    if (outsideBandAVerticalReach || brickMinimumY > maximumElevationMeters + upwardPadding ||
                        brickMaximumY < minimumElevationMeters - downwardPadding) {
                        // Coarse pre-pass surface cull: pure empty air or deep bedrock brick -> 0 pool slots allocated!
                        const std::uint32_t culledSentinel = brickMinimumY > maximumElevationMeters + upwardPadding
                                                                 ? sparseSdfBrickEmptyAirSentinel
                                                                 : sparseSdfBrickSolidInteriorSentinel;
                        if (previousSlot < sparseSdfTotalBrickSlotCapacity) {
                            quarantineSparseSdfBrickSlot(poolState, previousSlot, currentFrameNumber);
                        }
                        ring.slotByWrappedIndex[wrappedFlatIndex] = culledSentinel;
                        ring.coordinateByWrappedIndex[wrappedFlatIndex] = brickCoordinate;
                        ring.populatedByWrappedIndex[wrappedFlatIndex] = 1U;
                        indirectionUpdatesOut.push_back(SparseSdfIndirectionUpdate{
                            .texelCoordinateAndValue = {wrappedX, wrappedY, wrappedZ + zSliceOffset, culledSentinel},
                        });
                        continue;
                    }

                    // Surface-straddling brick: defer if progressive bake budget reached or pool temporarily saturated.
                    // ALWAYS write fallback sentinel to indirectionClipmapTexture so unwritten GPU texels NEVER read
                    // as Slot 0!
                    if (scheduledBakes >= bakeBudget || poolState.freeSlotIndices.empty()) {
                        poolState.hasPendingProgressiveBricks = true;
                        if (previousSlot < sparseSdfTotalBrickSlotCapacity) {
                            quarantineSparseSdfBrickSlot(poolState, previousSlot, currentFrameNumber);
                        }
                        ring.slotByWrappedIndex[wrappedFlatIndex] = deferredFallbackSentinel;
                        ring.populatedByWrappedIndex[wrappedFlatIndex] = 0U;
                        indirectionUpdatesOut.push_back(SparseSdfIndirectionUpdate{
                            .texelCoordinateAndValue = {wrappedX, wrappedY, wrappedZ + zSliceOffset,
                                                        deferredFallbackSentinel},
                        });
                        continue;
                    }

                    if (previousSlot < sparseSdfTotalBrickSlotCapacity) {
                        quarantineSparseSdfBrickSlot(poolState, previousSlot, currentFrameNumber);
                    }
                    const std::uint32_t allocatedSlot = poolState.freeSlotIndices.back();
                    poolState.freeSlotIndices.pop_back();
                    ++poolState.activeAllocatedSlotCount;
                    ++scheduledBakes;

                    ring.slotByWrappedIndex[wrappedFlatIndex] = allocatedSlot;
                    ring.coordinateByWrappedIndex[wrappedFlatIndex] = brickCoordinate;
                    ring.populatedByWrappedIndex[wrappedFlatIndex] = 1U;
                    indirectionUpdatesOut.push_back(SparseSdfIndirectionUpdate{
                        .texelCoordinateAndValue = {wrappedX, wrappedY, wrappedZ + zSliceOffset, allocatedSlot},
                    });
                    bakeJobsOut.push_back(SparseSdfBrickBakeJob{
                        .brickOriginAndRing = {brickIndexX, brickIndexY, brickIndexZ,
                                               static_cast<std::int32_t>(ringIndex)},
                        .atlasSlotAndFlags = {allocatedSlot, ring.horizontalDimension, ring.verticalDimension,
                                              zSliceOffset},
                    });
                }
            }
        }
    }
    if (!poolState.hasPendingProgressiveBricks) {
        poolState.warmedUp = true;
    }
}

} // namespace derivean::render::sparseSdf
