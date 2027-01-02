// Cohesive 4-ring Sparse SDF Brick Pool streaming planner (579 lines): power-of-two indirection wrapping, out-of-window
// brick eviction into the 3-frame quarantine, coarse-to-fine allocation with Ring 3 slot reservation, stationary-ring
// scan skip, and O(1) active brick bounds/proximity update.
#include "sparse-sdf/fn/SparseSdfBrickPoolOperations.hpp"

#include "branchless-math/fn/BranchlessSelection.hpp"
#include "meso-evolution/service/LiveMesoSurfaceTilePool.hpp"
#include "predictive-streaming/fn/PredictStreamingFocus.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/QueryColumnContextClipmapEnvelope.hpp"
#include "spatial-layout/fn/CompactMorton3D.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::terrain::sparseSdf {
namespace {

[[nodiscard]] std::uint32_t wrapRingCoordinatePowerOfTwo(std::int32_t coordinate,
                                                         std::uint32_t powerOfTwoDimension) noexcept {
    return static_cast<std::uint32_t>(coordinate) & (powerOfTwoDimension - 1U);
}

void evictOutOfWindowActiveRingBricks(SparseSdfBrickPoolState& poolState, std::uint32_t ringIndex,
                                      glm::ivec3 targetOrigin, std::uint64_t currentFrameNumber) {
    auto& ring = poolState.rings[ringIndex];
    const auto activeHorizontal = static_cast<std::int32_t>(ring.horizontalDimension);
    const auto activeVertical = static_cast<std::int32_t>(ring.verticalDimension);
    std::size_t index = 0U;
    while (index < poolState.activeBricks.size()) {
        const ActiveSparseSdfBrickRecord record = poolState.activeBricks[index];
        if (record.ringIndex != ringIndex) {
            ++index;
            continue;
        }
        const glm::ivec3 local = record.brickCoordinate - targetOrigin;
        if (local.x >= 0 && local.x < activeHorizontal && local.y >= 0 && local.y < activeVertical && local.z >= 0 &&
            local.z < activeHorizontal) {
            ++index;
            continue;
        }
        ring.slotByWrappedIndex[record.wrappedFlatIndex] = sparseSdfBrickEmptyAirSentinel;
        ring.populatedByWrappedIndex[record.wrappedFlatIndex] = 0U;
        markSparseSdfWrappedIndexDirty(ring, record.wrappedFlatIndex);
        // quarantineSparseSdfBrickSlot swap-pops activeBricks[index], so re-inspect index without incrementing.
        quarantineSparseSdfBrickSlot(poolState, record.slotIndex, currentFrameNumber);
    }
}

inline constexpr std::uint32_t sparseSdfRingThreeProtectedCapacitySlots = 12288U;
inline constexpr std::uint32_t sparseSdfRingThreeStreamingHeadroomSlots = 2048U;

[[nodiscard]] std::uint32_t countActiveBricksInRing(const SparseSdfBrickPoolState& poolState,
                                                    std::uint32_t targetRingIndex) noexcept {
    std::uint32_t activeCount = 0U;
    for (const ActiveSparseSdfBrickRecord& record : poolState.activeBricks) {
        activeCount += static_cast<std::uint32_t>(record.ringIndex == targetRingIndex);
    }
    return activeCount;
}

struct ReclaimableInnerRingBrickCandidate {
    std::uint32_t slotIndex = 0U;
    double evictionUrgencyScore = 0.0;
};

[[nodiscard]] bool comparePendingBrickCandidatesHigherPriorityFirst(
    const PendingSparseSdfBrickCandidate& firstCandidate,
    const PendingSparseSdfBrickCandidate& secondCandidate) noexcept {
    if (std::abs(firstCandidate.priorityScore - secondCandidate.priorityScore) > 1.0e-12) {
        return firstCandidate.priorityScore > secondCandidate.priorityScore;
    }
    if (firstCandidate.brickCoordinate.z != secondCandidate.brickCoordinate.z) {
        return firstCandidate.brickCoordinate.z < secondCandidate.brickCoordinate.z;
    }
    if (firstCandidate.brickCoordinate.x != secondCandidate.brickCoordinate.x) {
        return firstCandidate.brickCoordinate.x < secondCandidate.brickCoordinate.x;
    }
    return firstCandidate.brickCoordinate.y < secondCandidate.brickCoordinate.y;
}

void reclaimInnerRingSlotsForRingThree(SparseSdfBrickPoolState& poolState, std::uint64_t currentFrameNumber,
                                       std::uint32_t maximumSlotsToReclaim,
                                       const engine::predictiveStreaming::PredictiveStreamingFocus& evictionFocus) {
    std::uint32_t reclaimedCount = 0U;
    std::vector<ReclaimableInnerRingBrickCandidate> victimCandidates;
    // Evict outer inner rings first (2 -> 1 -> 0) and trailing behind-camera bricks before forward/safety-bubble ones.
    for (std::int32_t victimRingSigned = static_cast<std::int32_t>(sparseSdfRingCount) - 2;
         victimRingSigned >= 0 && reclaimedCount < maximumSlotsToReclaim; --victimRingSigned) {
        const auto victimRingIndex = static_cast<std::uint32_t>(victimRingSigned);
        auto& victimRing = poolState.rings[victimRingIndex];
        victimCandidates.clear();
        for (const ActiveSparseSdfBrickRecord& record : poolState.activeBricks) {
            if (record.ringIndex != victimRingIndex) {
                continue;
            }
            const glm::dvec3 brickCenterMeters{
                (static_cast<double>(record.brickCoordinate.x) + 0.5) * static_cast<double>(record.brickEdgeMeters),
                (static_cast<double>(record.brickCoordinate.y) + 0.5) * static_cast<double>(record.brickEdgeMeters),
                (static_cast<double>(record.brickCoordinate.z) + 0.5) * static_cast<double>(record.brickEdgeMeters),
            };
            const double evictionUrgency =
                engine::predictiveStreaming::evaluateDirectionalStreamingPriority(evictionFocus, brickCenterMeters)
                    .evictionUrgencyScore;
            victimCandidates.push_back(ReclaimableInnerRingBrickCandidate{
                .slotIndex = record.slotIndex,
                .evictionUrgencyScore = evictionUrgency,
            });
        }
        const std::uint32_t remainingToReclaim = maximumSlotsToReclaim - reclaimedCount;
        const std::size_t reclaimBatchCount =
            std::min<std::size_t>(victimCandidates.size(), static_cast<std::size_t>(remainingToReclaim));
        if (reclaimBatchCount < victimCandidates.size()) {
            std::partial_sort(victimCandidates.begin(),
                              victimCandidates.begin() + static_cast<std::ptrdiff_t>(reclaimBatchCount),
                              victimCandidates.end(),
                              [](const ReclaimableInnerRingBrickCandidate& firstCandidate,
                                 const ReclaimableInnerRingBrickCandidate& secondCandidate) noexcept {
                                  if (std::abs(firstCandidate.evictionUrgencyScore -
                                               secondCandidate.evictionUrgencyScore) > 1.0e-12) {
                                      return firstCandidate.evictionUrgencyScore > secondCandidate.evictionUrgencyScore;
                                  }
                                  return firstCandidate.slotIndex < secondCandidate.slotIndex;
                              });
        }
        for (std::size_t candidateIndex = 0U; candidateIndex < reclaimBatchCount; ++candidateIndex) {
            const std::uint32_t slotIndex = victimCandidates[candidateIndex].slotIndex;
            if (slotIndex >= poolState.activeBrickIndexBySlot.size()) {
                continue;
            }
            const std::uint32_t activeIndex = poolState.activeBrickIndexBySlot[slotIndex];
            if (activeIndex >= poolState.activeBricks.size()) {
                continue;
            }
            const ActiveSparseSdfBrickRecord record = poolState.activeBricks[activeIndex];
            victimRing.slotByWrappedIndex[record.wrappedFlatIndex] = sparseSdfBrickFallbackCoarserSentinel;
            victimRing.populatedByWrappedIndex[record.wrappedFlatIndex] = 0U;
            poolState.ringHasPendingBricks[victimRingIndex] = true;
            markSparseSdfWrappedIndexDirty(victimRing, record.wrappedFlatIndex);
            quarantineSparseSdfBrickSlot(poolState, record.slotIndex, currentFrameNumber);
            ++reclaimedCount;
        }
    }
}

void flushDeduplicatedRingIndirectionUpdates(SparseSdfRingResidentTable& ring, std::uint32_t ringIndex,
                                             std::vector<SparseSdfIndirectionUpdate>& indirectionUpdatesOut) {
    const std::uint32_t zSliceOffset = ringIndex * sparseSdfIndirectionZSliceStride;
    for (const std::uint32_t wrappedFlatIndex : ring.dirtyWrappedIndices) {
        ring.dirtyIndirectionMarks[wrappedFlatIndex] = 0U;
        const spatialLayout::SpatialCoordinates3D wrappedCoordinates =
            spatialLayout::decodeMortonTiled4x4x4VerticalFirst3D(ring.wrappedMicroBrickMortonLayout, wrappedFlatIndex);
        indirectionUpdatesOut.push_back(SparseSdfIndirectionUpdate{
            .texelCoordinateAndValue = {wrappedCoordinates.coordinateX, wrappedCoordinates.coordinateY,
                                        wrappedCoordinates.coordinateZ + zSliceOffset,
                                        ring.slotByWrappedIndex[wrappedFlatIndex]},
        });
    }
    ring.dirtyWrappedIndices.clear();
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
    poolState.activeBricks.clear();
    poolState.activeBrickIndexBySlot.assign(sparseSdfTotalBrickSlotCapacity, sparseSdfInvalidActiveBrickIndex);
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfRingCount; ++ringIndex) {
        const auto& configuration = sparseSdfRingConfigurations[ringIndex];
        auto& ring = poolState.rings[ringIndex];
        ring.horizontalDimension = configuration.gridDimensionHorizontal;
        ring.verticalDimension = configuration.gridDimensionVertical;
        ring.wrapHorizontalDimension = configuration.wrapDimensionHorizontal;
        ring.wrapVerticalDimension = configuration.wrapDimensionVertical;
        ring.wrappedMicroBrickMortonLayout = spatialLayout::makeCompactMorton3DLayoutDescriptor(
            ring.wrapHorizontalDimension >> spatialLayout::mortonBrick4DimensionShift,
            ring.wrapVerticalDimension >> spatialLayout::mortonBrick4DimensionShift,
            ring.wrapHorizontalDimension >> spatialLayout::mortonBrick4DimensionShift);
        ring.brickEdgeMeters = configuration.brickEdgeMeters;
        const std::size_t cellCount = static_cast<std::size_t>(ring.wrapHorizontalDimension) *
                                      ring.wrapVerticalDimension * ring.wrapHorizontalDimension;
        ring.slotByWrappedIndex.assign(cellCount, sparseSdfBrickEmptyAirSentinel);
        ring.coordinateByWrappedIndex.assign(cellCount, glm::ivec3{0, 0, 0});
        ring.populatedByWrappedIndex.assign(cellCount, 0U);
        ring.dirtyIndirectionMarks.assign(cellCount, 0U);
        ring.dirtyWrappedIndices.clear();
        poolState.ringOrigins[ringIndex] = glm::ivec3{0, 0, 0};
        poolState.ringInitialized[ringIndex] = false;
        poolState.ringHasPendingBricks[ringIndex] = false;
    }
    poolState.activeAllocatedSlotCount = 0U;
    poolState.activeBricksMinimumElevationMeters = -1.0e6f;
    poolState.activeBricksMaximumElevationMeters = 1.0e6f;
    poolState.minimumDistanceToActiveBrickMeters = 1.0e6f;
    poolState.lastPlannedObserverChartMeters = glm::vec3{0.0f, 0.0f, 0.0f};
    poolState.hasLastPlannedObserverSnapshot = false;
    poolState.hasPendingProgressiveBricks = false;
    poolState.hasPendingRingThreeBricks = false;
    poolState.ringThreeWarmedUp = false;
    poolState.warmedUp = false;
    poolState.initialized = true;
}

void planSparseSdfFrameBrickStreaming(SparseSdfBrickPoolState& poolState, glm::vec3 observerChartMeters,
                                      float groundElevationUnderObserverMeters,
                                      const ColumnContextClipmapState& clipmapState, std::uint64_t currentFrameNumber,
                                      bool forceFullRebuild, bool allowProgressiveStreaming,
                                      std::vector<SparseSdfIndirectionUpdate>& indirectionUpdatesOut,
                                      std::vector<SparseSdfBrickBakeJob>& bakeJobsOut,
                                      const meso_evolution::LiveMesoSurfaceTilePool* liveMesoSurfaceTilePool,
                                      const engine::predictiveStreaming::PredictiveStreamingMotion* streamingMotion) {
    if (!poolState.initialized) {
        resetSparseSdfBrickPool(poolState);
    }
    indirectionUpdatesOut.clear();
    bakeJobsOut.clear();
    const std::array<bool, sparseSdfRingCount> previousRingHasPendingBricks = poolState.ringHasPendingBricks;
    poolState.ringHasPendingBricks.fill(false);
    poolState.hasPendingProgressiveBricks = false;
    poolState.hasPendingRingThreeBricks = false;

    if (forceFullRebuild) {
        // Evict all currently allocated bricks into the 3-frame quarantine so we never overwrite in-flight GPU slots.
        evictAllSparseSdfRingSlots(poolState, currentFrameNumber);
    }

    releaseMaturedSparseSdfQuarantineSlots(poolState, currentFrameNumber);
    bool allRingsSkippedScan = !forceFullRebuild;
    const std::uint32_t progressiveBakeBudget = poolState.ringThreeWarmedUp
                                                    ? sparseSdfProgressiveBrickBakeBudgetPerFrame
                                                    : sparseSdfInitialWarmupBrickBakeBudgetPerFrame;
    const std::uint32_t bakeBudget =
        allowProgressiveStreaming ? progressiveBakeBudget : std::numeric_limits<std::uint32_t>::max();
    std::uint32_t scheduledBakes = 0U;
    std::uint32_t reservedFreeSlotsForRingThree = 0U;

    const glm::dvec2 observerHorizontalChartMeters{static_cast<double>(observerChartMeters.x),
                                                   static_cast<double>(observerChartMeters.z)};
    const glm::dvec3 observerChartDouble{observerChartMeters};
    const glm::dvec3 motionVelocityMetersPerSecond =
        streamingMotion != nullptr ? streamingMotion->velocityMetersPerSecond : glm::dvec3{0.0, 0.0, 0.0};
    const glm::dvec3 motionForwardDirection = (streamingMotion != nullptr && streamingMotion->hasForwardDirection)
                                                  ? streamingMotion->forwardDirectionUnit
                                                  : glm::dvec3{0.0, 0.0, 0.0};
    const glm::dvec2 horizontalVelocityMetersPerSecond{motionVelocityMetersPerSecond.x,
                                                       motionVelocityMetersPerSecond.z};
    const glm::dvec2 horizontalForwardDirection{motionForwardDirection.x, motionForwardDirection.z};

    std::vector<PendingSparseSdfBrickCandidate>& pendingRingCandidates = poolState.scratchPendingRingCandidates;
    if (pendingRingCandidates.capacity() < 2048U) {
        pendingRingCandidates.reserve(2048U);
    }

    // Allocate COARSE-TO-FINE (Ring 3 -> 2 -> 1 -> 0) so the entire 0..150 m Band A envelope always has 100% resident
    // SDF coverage even under tight progressive streaming budgets, and inner rings seamlessly fall through via
    // sparseSdfBrickFallbackCoarserSentinel when deferred or saturated (NEVER leaving an unwritten 0 = slot 0 texel!).
    for (std::int32_t ringSigned = static_cast<std::int32_t>(sparseSdfRingCount) - 1; ringSigned >= 0; --ringSigned) {
        const auto ringIndex = static_cast<std::uint32_t>(ringSigned);
        const bool isOutermostRing = (ringIndex + 1U == sparseSdfRingCount);
        const std::uint32_t minimumFreeSlotsAfterAllocation = isOutermostRing ? 0U : reservedFreeSlotsForRingThree;
        auto& ring = poolState.rings[ringIndex];
        const float brickEdge = ring.brickEdgeMeters;
        const float voxelSize = brickEdge * 0.125f;
        const float halfHeightMeters = 0.5f * static_cast<float>(ring.verticalDimension) * brickEdge;
        const double ringHalfHorizontalMeters = 0.5 * static_cast<double>(ring.horizontalDimension) * brickEdge;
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

        engine::predictiveStreaming::PredictiveStreamingParameters ringWindowParameters{};
        ringWindowParameters.baseRadiusMeters = ringHalfHorizontalMeters;
        ringWindowParameters.safetyBubbleRadiusMeters = 0.30 * ringHalfHorizontalMeters;
        ringWindowParameters.lookaheadSeconds = 1.5;
        ringWindowParameters.maximumLeadOffsetMeters = 0.30 * ringHalfHorizontalMeters;
        ringWindowParameters.stationaryViewBiasFraction = 0.0;
        const engine::predictiveStreaming::PredictiveStreamingFocus ringWindowFocus =
            engine::predictiveStreaming::predictStreamingFocusHorizontal(
                observerHorizontalChartMeters, horizontalVelocityMetersPerSecond, horizontalForwardDirection,
                ringWindowParameters);

        engine::predictiveStreaming::PredictiveStreamingParameters ringPriorityParameters = ringWindowParameters;
        ringPriorityParameters.safetyBubbleRadiusMeters = std::min(ringHalfHorizontalMeters * 0.25, 16.0);
        ringPriorityParameters.stationaryViewBiasFraction =
            (streamingMotion != nullptr && streamingMotion->hasForwardDirection) ? 0.15 : 0.0;
        const engine::predictiveStreaming::PredictiveStreamingFocus ringPriorityFocus =
            engine::predictiveStreaming::predictStreamingFocus(observerChartDouble, motionVelocityMetersPerSecond,
                                                               motionForwardDirection, ringPriorityParameters);

        const glm::ivec3 targetOrigin{
            static_cast<std::int32_t>(std::floor(ringWindowFocus.focusCenterMeters.x / brickEdge)) -
                static_cast<std::int32_t>(ring.horizontalDimension / 2U),
            static_cast<std::int32_t>(std::floor(verticalCenterMeters / brickEdge)) -
                static_cast<std::int32_t>(ring.verticalDimension / 2U),
            static_cast<std::int32_t>(std::floor(ringWindowFocus.focusCenterMeters.z / brickEdge)) -
                static_cast<std::int32_t>(ring.horizontalDimension / 2U),
        };
        const bool originShifted =
            !poolState.ringInitialized[ringIndex] || poolState.ringOrigins[ringIndex] != targetOrigin;
        const bool ringCanSkipFullScan = !forceFullRebuild && !originShifted &&
                                         !previousRingHasPendingBricks[ringIndex] &&
                                         !poolState.ringHasPendingBricks[ringIndex] && ring.dirtyWrappedIndices.empty();
        poolState.ringOrigins[ringIndex] = targetOrigin;
        poolState.ringInitialized[ringIndex] = true;
        if (ringCanSkipFullScan) {
            if (isOutermostRing) {
                const std::uint32_t ringThreeActiveSlots = countActiveBricksInRing(poolState, ringIndex);
                reservedFreeSlotsForRingThree =
                    ringThreeActiveSlots < sparseSdfRingThreeProtectedCapacitySlots
                        ? std::max(sparseSdfRingThreeProtectedCapacitySlots - ringThreeActiveSlots,
                                   sparseSdfRingThreeStreamingHeadroomSlots)
                        : sparseSdfRingThreeStreamingHeadroomSlots;
            }
            continue;
        }
        allRingsSkippedScan = false;
        if (originShifted && (ring.wrapHorizontalDimension != ring.horizontalDimension ||
                              ring.wrapVerticalDimension != ring.verticalDimension)) {
            evictOutOfWindowActiveRingBricks(poolState, ringIndex, targetOrigin, currentFrameNumber);
        }

        const std::uint32_t zSliceOffset = ringIndex * sparseSdfIndirectionZSliceStride;
        const std::uint32_t deferredFallbackSentinel = ringIndex + 1U < sparseSdfRingCount
                                                           ? sparseSdfBrickFallbackCoarserSentinel
                                                           : sparseSdfBrickUnbakedHeightfieldSentinel;
        const bool fastSmallVerticalMicroBrickStep =
            (ring.wrappedMicroBrickMortonLayout.bitsY == ring.wrappedMicroBrickMortonLayout.commonCubeBits) &&
            ((ring.wrapVerticalDimension >> spatialLayout::mortonBrick4DimensionShift) <= 8U);
        pendingRingCandidates.clear();
        for (std::uint32_t localIndexZ = 0U; localIndexZ < ring.horizontalDimension; ++localIndexZ) {
            const std::int32_t brickIndexZ = targetOrigin.z + static_cast<std::int32_t>(localIndexZ);
            const std::uint32_t wrappedZ = wrapRingCoordinatePowerOfTwo(brickIndexZ, ring.wrapHorizontalDimension);
            const float minimumSouth = static_cast<float>(brickIndexZ) * brickEdge;
            const float maximumSouth = minimumSouth + brickEdge;
            const std::uint32_t microBrickZ = wrappedZ >> spatialLayout::mortonBrick4DimensionShift;
            const std::uint32_t intraBrickZBits = (wrappedZ & spatialLayout::mortonBrick4CoordinateMask) << 4U;
            for (std::uint32_t localIndexX = 0U; localIndexX < ring.horizontalDimension; ++localIndexX) {
                const std::int32_t brickIndexX = targetOrigin.x + static_cast<std::int32_t>(localIndexX);
                const std::uint32_t wrappedX = wrapRingCoordinatePowerOfTwo(brickIndexX, ring.wrapHorizontalDimension);
                const float minimumEast = static_cast<float>(brickIndexX) * brickEdge;
                const float maximumEast = minimumEast + brickEdge;
                const std::uint32_t columnHorizontalMicroBrickBase = spatialLayout::encodeCompactMorton3D(
                    ring.wrappedMicroBrickMortonLayout, wrappedX >> spatialLayout::mortonBrick4DimensionShift, 0U,
                    microBrickZ);
                const std::uint32_t columnIntraBrickHorizontalBits =
                    intraBrickZBits | ((wrappedX & spatialLayout::mortonBrick4CoordinateMask) << 2U);

                // Evaluate coarse 2D height + upward/downward overhang envelope ONCE per vertical brick column!
                float minimumElevationMeters = 0.0f;
                float maximumElevationMeters = 0.0f;
                float upwardMargin = 2.0f;
                float downwardMargin = 2.0f;
                bool columnEnvelopeEvaluated = false;

                for (std::uint32_t localIndexY = 0U; localIndexY < ring.verticalDimension; ++localIndexY) {
                    const std::int32_t brickIndexY = targetOrigin.y + static_cast<std::int32_t>(localIndexY);
                    const std::uint32_t wrappedY =
                        wrapRingCoordinatePowerOfTwo(brickIndexY, ring.wrapVerticalDimension);
                    const std::uint32_t wrappedFlatIndex =
                        fastSmallVerticalMicroBrickStep
                            ? (((columnHorizontalMicroBrickBase |
                                 spatialLayout::morton3DShiftedSmallYTable[wrappedY >>
                                                                           spatialLayout::mortonBrick4DimensionShift])
                                << spatialLayout::mortonBrick4CellsPerBrickShift) |
                               columnIntraBrickHorizontalBits | (wrappedY & spatialLayout::mortonBrick4CoordinateMask))
                            : spatialLayout::encodeMortonTiled4x4x4VerticalFirst3D(ring.wrappedMicroBrickMortonLayout,
                                                                                   wrappedX, wrappedY, wrappedZ);
                    const glm::ivec3 brickCoordinate{brickIndexX, brickIndexY, brickIndexZ};
                    if (ring.populatedByWrappedIndex[wrappedFlatIndex] != 0U &&
                        ring.coordinateByWrappedIndex[wrappedFlatIndex] == brickCoordinate) {
                        continue;
                    }

                    if (!columnEnvelopeEvaluated) {
                        queryColumnContextElevationEnvelopeMeters(clipmapState, minimumEast, maximumEast, minimumSouth,
                                                                  maximumSouth, minimumElevationMeters,
                                                                  maximumElevationMeters, upwardMargin, downwardMargin);
                        if (liveMesoSurfaceTilePool != nullptr) {
                            double mesoMinimumDeltaMeters = 0.0;
                            double mesoMaximumDeltaMeters = 0.0;
                            if (liveMesoSurfaceTilePool->queryGroundElevationDeltaEnvelopeMeters(
                                    minimumEast, maximumEast, minimumSouth, maximumSouth, mesoMinimumDeltaMeters,
                                    mesoMaximumDeltaMeters)) {
                                // Shift the Band A column envelope onto H_clipmap + [minDelta, maxDelta] without
                                // inflating vertically when the whole cell shifted uniformly!
                                minimumElevationMeters += static_cast<float>(mesoMinimumDeltaMeters);
                                maximumElevationMeters += static_cast<float>(mesoMaximumDeltaMeters);
                            }
                        }
                        columnEnvelopeEvaluated = true;
                    }
                    const float brickMinimumY = static_cast<float>(brickIndexY) * brickEdge;
                    const float brickMaximumY = brickMinimumY + brickEdge;
                    const float bandAVerticalReachMeters = sparseSdfBandAOuterRadiusMeters + brickEdge;
                    const bool outsideBandAVerticalReach =
                        brickMinimumY > observerChartMeters.y + bandAVerticalReachMeters ||
                        brickMaximumY < observerChartMeters.y - bandAVerticalReachMeters;
                    const float upwardPadding = upwardMargin + 1.5f * voxelSize + 0.25f * brickEdge;
                    const float downwardPadding = downwardMargin + 1.5f * voxelSize + 0.25f * brickEdge;

                    const std::uint32_t previousSlot = ring.slotByWrappedIndex[wrappedFlatIndex];
                    const bool strictlyAboveTerrain = brickMinimumY > maximumElevationMeters + upwardPadding;
                    const bool strictlyBelowTerrain = brickMaximumY < minimumElevationMeters - downwardPadding;
                    if (strictlyAboveTerrain || strictlyBelowTerrain || outsideBandAVerticalReach) {
                        // Coarse pre-pass surface cull: strictly above terrain -> EmptyAir, strictly below ->
                        // SolidInterior, otherwise outside Band A reach -> UnbakedHeightfield (never fake SolidInterior
                        // on tall ridges or EmptyAir on out-of-reach terrain!).
                        const std::uint32_t culledSentinel = engine::branchlessMath::selectBranchlessUint32(
                            strictlyAboveTerrain, sparseSdfBrickEmptyAirSentinel,
                            engine::branchlessMath::selectBranchlessUint32(strictlyBelowTerrain,
                                                                           sparseSdfBrickSolidInteriorSentinel,
                                                                           sparseSdfBrickUnbakedHeightfieldSentinel));
                        if (previousSlot < sparseSdfTotalBrickSlotCapacity) {
                            quarantineSparseSdfBrickSlot(poolState, previousSlot, currentFrameNumber);
                        }
                        ring.slotByWrappedIndex[wrappedFlatIndex] = culledSentinel;
                        ring.coordinateByWrappedIndex[wrappedFlatIndex] = brickCoordinate;
                        ring.populatedByWrappedIndex[wrappedFlatIndex] = 1U;
                        markSparseSdfWrappedIndexDirty(ring, wrappedFlatIndex);
                        continue;
                    }

                    pendingRingCandidates.push_back(PendingSparseSdfBrickCandidate{
                        .brickCoordinate = brickCoordinate,
                        .wrappedFlatIndex = wrappedFlatIndex,
                        .priorityScore = 0.0,
                    });
                }
            }
        }

        const std::size_t remainingBakeBudget =
            (scheduledBakes < bakeBudget) ? static_cast<std::size_t>(bakeBudget - scheduledBakes) : 0U;
        const std::size_t availableFreeSlots =
            (poolState.freeSlotIndices.size() > minimumFreeSlotsAfterAllocation)
                ? (poolState.freeSlotIndices.size() - minimumFreeSlotsAfterAllocation)
                : 0U;
        const std::size_t allocatableCandidateCount =
            std::min({pendingRingCandidates.size(), remainingBakeBudget, availableFreeSlots});

        // Only evaluate directional ellipsoid scores and partial-sort when progressive budget or slots are contested!
        if (allocatableCandidateCount > 0U && allocatableCandidateCount < pendingRingCandidates.size()) {
            for (PendingSparseSdfBrickCandidate& candidate : pendingRingCandidates) {
                const glm::dvec3 brickCenterMeters{
                    (static_cast<double>(candidate.brickCoordinate.x) + 0.5) * static_cast<double>(brickEdge),
                    (static_cast<double>(candidate.brickCoordinate.y) + 0.5) * static_cast<double>(brickEdge),
                    (static_cast<double>(candidate.brickCoordinate.z) + 0.5) * static_cast<double>(brickEdge),
                };
                candidate.priorityScore = engine::predictiveStreaming::evaluateDirectionalStreamingPriority(
                                              ringPriorityFocus, brickCenterMeters)
                                              .priorityScore;
            }
            std::partial_sort(pendingRingCandidates.begin(),
                              pendingRingCandidates.begin() + static_cast<std::ptrdiff_t>(allocatableCandidateCount),
                              pendingRingCandidates.end(), comparePendingBrickCandidatesHigherPriorityFirst);
        }

        for (std::size_t candidateIndex = 0U; candidateIndex < pendingRingCandidates.size(); ++candidateIndex) {
            const PendingSparseSdfBrickCandidate& candidate = pendingRingCandidates[candidateIndex];
            const std::uint32_t previousSlot = ring.slotByWrappedIndex[candidate.wrappedFlatIndex];
            if (candidateIndex >= allocatableCandidateCount) {
                poolState.ringHasPendingBricks[ringIndex] = true;
                poolState.hasPendingProgressiveBricks = true;
                if (isOutermostRing) {
                    poolState.hasPendingRingThreeBricks = true;
                }
                if (previousSlot < sparseSdfTotalBrickSlotCapacity) {
                    quarantineSparseSdfBrickSlot(poolState, previousSlot, currentFrameNumber);
                }
                ring.slotByWrappedIndex[candidate.wrappedFlatIndex] = deferredFallbackSentinel;
                ring.populatedByWrappedIndex[candidate.wrappedFlatIndex] = 0U;
                markSparseSdfWrappedIndexDirty(ring, candidate.wrappedFlatIndex);
                continue;
            }

            if (previousSlot < sparseSdfTotalBrickSlotCapacity) {
                quarantineSparseSdfBrickSlot(poolState, previousSlot, currentFrameNumber);
            }
            const std::uint32_t allocatedSlot = poolState.freeSlotIndices.back();
            poolState.freeSlotIndices.pop_back();
            ++poolState.activeAllocatedSlotCount;
            ++scheduledBakes;

            ring.slotByWrappedIndex[candidate.wrappedFlatIndex] = allocatedSlot;
            ring.coordinateByWrappedIndex[candidate.wrappedFlatIndex] = candidate.brickCoordinate;
            ring.populatedByWrappedIndex[candidate.wrappedFlatIndex] = 1U;
            markSparseSdfWrappedIndexDirty(ring, candidate.wrappedFlatIndex);
            registerActiveSparseSdfBrick(poolState, ActiveSparseSdfBrickRecord{
                                                        .brickCoordinate = candidate.brickCoordinate,
                                                        .slotIndex = allocatedSlot,
                                                        .ringIndex = ringIndex,
                                                        .wrappedFlatIndex = candidate.wrappedFlatIndex,
                                                        .brickEdgeMeters = brickEdge,
                                                    });
            bakeJobsOut.push_back(SparseSdfBrickBakeJob{
                .brickOriginAndRing = {candidate.brickCoordinate.x, candidate.brickCoordinate.y,
                                       candidate.brickCoordinate.z, static_cast<std::int32_t>(ringIndex)},
                .atlasSlotAndFlags = {allocatedSlot, ring.horizontalDimension, ring.verticalDimension, zSliceOffset},
            });
        }

        // Emit strictly ONE indirection update per changed wrapped texel so eviction and allocation NEVER race on GPU!
        flushDeduplicatedRingIndirectionUpdates(ring, ringIndex, indirectionUpdatesOut);
        if (isOutermostRing) {
            const std::uint32_t ringThreeActiveSlots = countActiveBricksInRing(poolState, ringIndex);
            reservedFreeSlotsForRingThree =
                ringThreeActiveSlots < sparseSdfRingThreeProtectedCapacitySlots
                    ? std::max(sparseSdfRingThreeProtectedCapacitySlots - ringThreeActiveSlots,
                               sparseSdfRingThreeStreamingHeadroomSlots)
                    : sparseSdfRingThreeStreamingHeadroomSlots;
            if (poolState.hasPendingRingThreeBricks && poolState.freeSlotIndices.empty()) {
                // Reclaim a bounded slice of fine inner-ring slots into 3-frame quarantine if Ring 3 ever exceeds its
                // protected floor, evicting trailing behind-camera bricks first.
                reclaimInnerRingSlotsForRingThree(poolState, currentFrameNumber,
                                                  sparseSdfProgressiveBrickBakeBudgetPerFrame, ringPriorityFocus);
            }
        }
    }
    if (!poolState.hasPendingRingThreeBricks) {
        poolState.ringThreeWarmedUp = true;
    }
    if (!poolState.hasPendingProgressiveBricks) {
        poolState.warmedUp = true;
    }

    if (allRingsSkippedScan && poolState.hasLastPlannedObserverSnapshot &&
        poolState.lastPlannedObserverChartMeters == observerChartMeters) {
        return;
    }
    poolState.lastPlannedObserverChartMeters = observerChartMeters;
    poolState.hasLastPlannedObserverSnapshot = true;

    if (poolState.activeBricks.empty()) {
        poolState.activeBricksMinimumElevationMeters = -1.0e6f;
        poolState.activeBricksMaximumElevationMeters = 1.0e6f;
        poolState.minimumDistanceToActiveBrickMeters = 1.0e6f;
    } else {
        float minimumY = std::numeric_limits<float>::max();
        float maximumY = std::numeric_limits<float>::lowest();
        float minimumDistanceSquared = std::numeric_limits<float>::max();
        for (const ActiveSparseSdfBrickRecord& record : poolState.activeBricks) {
            const float brickMinimumX = static_cast<float>(record.brickCoordinate.x) * record.brickEdgeMeters;
            const float brickMinimumY = static_cast<float>(record.brickCoordinate.y) * record.brickEdgeMeters;
            const float brickMinimumZ = static_cast<float>(record.brickCoordinate.z) * record.brickEdgeMeters;
            const float brickMaximumX = brickMinimumX + record.brickEdgeMeters;
            const float brickMaximumY = brickMinimumY + record.brickEdgeMeters;
            const float brickMaximumZ = brickMinimumZ + record.brickEdgeMeters;
            minimumY = std::min(minimumY, brickMinimumY);
            maximumY = std::max(maximumY, brickMaximumY);
            const float deltaX =
                std::max({brickMinimumX - observerChartMeters.x, 0.0f, observerChartMeters.x - brickMaximumX});
            const float deltaY =
                std::max({brickMinimumY - observerChartMeters.y, 0.0f, observerChartMeters.y - brickMaximumY});
            const float deltaZ =
                std::max({brickMinimumZ - observerChartMeters.z, 0.0f, observerChartMeters.z - brickMaximumZ});
            minimumDistanceSquared =
                std::min(minimumDistanceSquared, deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ);
        }
        poolState.activeBricksMinimumElevationMeters = minimumY;
        poolState.activeBricksMaximumElevationMeters = maximumY;
        poolState.minimumDistanceToActiveBrickMeters = std::sqrt(std::max(minimumDistanceSquared, 0.0f));
    }
}

} // namespace derivean::terrain::sparseSdf
