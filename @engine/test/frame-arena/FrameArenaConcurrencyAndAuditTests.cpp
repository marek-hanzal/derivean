// Cohesive frame-arena concurrency and hot-path audit test suite (265 lines): verifies WorkQueue per-thread scratch
// isolation, per-frame reset lifecycle, bolide forecast rewind, fixed tile key parity, and H06 seam batch validation.
#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-flow-patch/fn/ResolveSurfaceFlowNeighborhood.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/service/SurfaceFlowSeamFluxHistory.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::frameArena;
using namespace derivean::engine::surfaceFlowPatch;

[[nodiscard]] bool checkParallelWorkerScratchIsolation() {
    core::WorkQueue workQueue{4U, core::threading::ThreadQualityOfService::PerformanceCore};
    constexpr std::size_t roundCount = 16U;
    constexpr std::size_t tasksPerRound = 128U;
    std::atomic<bool> anyFailure{false};

    for (std::size_t roundIndex = 0U; roundIndex < roundCount; ++roundIndex) {
        workQueue.runBatch(tasksPerRound, [&](std::size_t taskIndex) {
            LinearBumpArena& scratchArena = acquireCurrentThreadScratchArena();
            const std::size_t usedBefore = scratchArena.usedBytes();
            const std::uint64_t overflowBefore = scratchArena.statistics().overflowFallbackCount;
            {
                const ScopedFrameArenaCheckpoint checkpoint{scratchArena};
                auto values = makeArenaVector<std::uint64_t>(scratchArena, 256U);
                ArenaFlatIdentifierSet visited{scratchArena};
                initializeArenaFlatIdentifierSet(visited, 128U);
                const std::uint64_t salt = (static_cast<std::uint64_t>(roundIndex) << 16U) ^ taskIndex;
                for (std::uint32_t itemIndex = 0U; itemIndex < 256U; ++itemIndex) {
                    values.push_back((salt + itemIndex) * 2654435761ULL);
                    if (itemIndex < 128U) {
                        static_cast<void>(insertArenaFlatIdentifier(visited, itemIndex * 5U + 1U));
                    }
                }
                for (std::uint32_t itemIndex = 0U; itemIndex < 256U; ++itemIndex) {
                    if (values[itemIndex] != (salt + itemIndex) * 2654435761ULL) {
                        anyFailure.store(true, std::memory_order_relaxed);
                        return;
                    }
                    if (itemIndex < 128U && !containsArenaFlatIdentifier(visited, itemIndex * 5U + 1U)) {
                        anyFailure.store(true, std::memory_order_relaxed);
                        return;
                    }
                }
            }
            if (scratchArena.usedBytes() != usedBefore ||
                scratchArena.statistics().overflowFallbackCount != overflowBefore) {
                anyFailure.store(true, std::memory_order_relaxed);
            }
        });
    }

    const AggregatedFrameArenaStatistics aggregated = collectAggregatedScratchArenaStatistics();
    if (anyFailure.load(std::memory_order_relaxed)) {
        std::fprintf(stderr, "[FAIL] frameArena: WorkQueue worker scratch arena corruption or overflow\n");
        return false;
    }
    if (aggregated.registeredThreadArenaCount < 2U || aggregated.totalOverflowFallbackCount != 0U) {
        std::fprintf(stderr,
                     "[FAIL] frameArena: unexpected aggregated worker scratch telemetry (arenas=%zu overflow=%llu)\n",
                     aggregated.registeredThreadArenaCount,
                     static_cast<unsigned long long>(aggregated.totalOverflowFallbackCount));
        return false;
    }
    return true;
}

[[nodiscard]] bool checkPerFrameResetLifecycle() {
    LinearBumpArena& frameArena = acquireCurrentThreadFrameArena();
    FrameArenaMemoryResource& frameResource = acquireCurrentThreadFrameMemoryResource();
    const std::uint64_t initialResets = frameArena.statistics().resetCount;
    const std::uint64_t initialOverflows = frameArena.statistics().overflowFallbackCount;

    for (std::uint32_t frameIndex = 0U; frameIndex < 200U; ++frameIndex) {
        const ScopedFrameArenaReset resetGuard;
        std::pmr::vector<float> frameScratch(1024U, static_cast<float>(frameIndex), &frameResource);
        auto labels = makeArenaString(frameArena, 128U);
        labels.append("frame-arena-per-frame-reset-verification");
        if (frameScratch[1023U] != static_cast<float>(frameIndex) || frameArena.usedBytes() == 0U) {
            std::fprintf(stderr, "[FAIL] frameArena: frame-arena write mismatch on frame %u\n", frameIndex);
            return false;
        }
    }

    const FrameArenaStatistics finalStatistics = frameArena.statistics();
    if (finalStatistics.usedBytes != 0U || finalStatistics.resetCount < initialResets + 400U ||
        finalStatistics.overflowFallbackCount != initialOverflows) {
        std::fprintf(stderr,
                     "[FAIL] frameArena: per-frame reset lifecycle failed (used=%zu resets=%llu overflow=%llu)\n",
                     finalStatistics.usedBytes, static_cast<unsigned long long>(finalStatistics.resetCount),
                     static_cast<unsigned long long>(finalStatistics.overflowFallbackCount));
        return false;
    }

    // Verify hot-path bolide horizon scan rewinds the scratch arena cleanly with zero overflow fallback.
    LinearBumpArena& scratchArena = acquireCurrentThreadScratchArena();
    const std::size_t scratchUsedBefore = scratchArena.usedBytes();
    const std::uint64_t scratchOverflowBefore = scratchArena.statistics().overflowFallbackCount;
    const surfaceBolides::BolideForecastQuery bolideQuery{
        .planetSeed = 42U,
        .startTimestamp = {.wholeSeconds = 1'000'000, .fractionalSeconds = 0.0},
        .lookaheadDurationSeconds = 5.0,
        .maximumForecastCount = 16U,
        .planetRadiusMeters = 6'371'000.0,
        .surfaceGravityMetersPerSecondSquared = 9.81,
        .escapeVelocityMetersPerSecond = 11'186.0,
        .filterByObserverRange = true,
        .observerDirectionUnit = {0.0, 1.0, 0.0},
        .maximumObserverSurfaceRangeMeters = 100'000.0,
    };
    const auto bolideForecasts = surfaceBolides::forecastUpcomingBolideImpacts(bolideQuery);
    static_cast<void>(bolideForecasts);
    if (scratchArena.usedBytes() != scratchUsedBefore ||
        scratchArena.statistics().overflowFallbackCount != scratchOverflowBefore) {
        std::fprintf(stderr, "[FAIL] frameArena: bolide forecast leaked scratch arena bytes or overflowed\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool checkSurfaceFlowFixedKeysAndSeamBatchValidation() {
    constexpr double earthRadiusMeters = 6'371'000.0;
    const std::int64_t maximumIndex = maximumCubeFaceTileIndex(earthRadiusMeters);
    const std::array<WorldSurfaceFlowTileKey, 4U> probeKeys{{
        WorldSurfaceFlowTileKey{.sourceRunIdentity = 1U,
                                .sourceMatterRevision = 1U,
                                .cubeFaceIndex = 0U,
                                .tileHorizontalIndex = 0,
                                .tileVerticalIndex = 0},
        WorldSurfaceFlowTileKey{.sourceRunIdentity = 1U,
                                .sourceMatterRevision = 1U,
                                .cubeFaceIndex = 2U,
                                .tileHorizontalIndex = 12,
                                .tileVerticalIndex = -9},
        WorldSurfaceFlowTileKey{.sourceRunIdentity = 1U,
                                .sourceMatterRevision = 1U,
                                .cubeFaceIndex = 1U,
                                .tileHorizontalIndex = maximumIndex,
                                .tileVerticalIndex = 0},
        WorldSurfaceFlowTileKey{.sourceRunIdentity = 1U,
                                .sourceMatterRevision = 1U,
                                .cubeFaceIndex = 4U,
                                .tileHorizontalIndex = maximumIndex,
                                .tileVerticalIndex = -maximumIndex},
    }};
    for (const auto& probeKey : probeKeys) {
        const FixedSurfaceFlowTileKeyBuffer fixedDomain =
            resolveCanonicalDomainTileKeysFixed(probeKey, earthRadiusMeters);
        const std::vector<WorldSurfaceFlowTileKey> referenceDomain =
            resolveCanonicalDomainTileKeys(probeKey, earthRadiusMeters);
        if (!std::ranges::equal(fixedDomain.span(), referenceDomain)) {
            std::fprintf(stderr, "[FAIL] frameArena: fixed canonical domain keys diverged from reference\n");
            return false;
        }
        const FixedSurfaceFlowTileKeyBuffer fixedMoore =
            collectMooreNeighborhoodTileKeysFixed(probeKey, earthRadiusMeters);
        const std::vector<WorldSurfaceFlowTileKey> referenceMoore =
            collectMooreNeighborhoodTileKeys(probeKey, earthRadiusMeters);
        if (!std::ranges::equal(fixedMoore.span(), referenceMoore)) {
            std::fprintf(stderr, "[FAIL] frameArena: fixed Moore neighborhood keys diverged from reference\n");
            return false;
        }
    }

    // Verify SurfaceFlowSeamFluxHistory::validateAppendViewBatch enforces H06 atomicity with zero mutation on error.
    SurfaceFlowSeamFluxHistory history{3U};
    const std::array<double, 4U> volumeOne{1.0, 2.0, -0.5, 0.0};
    const std::array<double, 4U> massOne{1000.0, 2000.0, -500.0, 0.0};
    const std::array<double, 4U> bulkOne{1.0e6, 2.0e6, -5.0e5, 0.0};
    const std::array<double, 4U> skinOne{1.0e3, -2.0e3, 0.0, 0.0};
    const SurfaceFlowSeamFluxView viewOne{
        .canonicalSubstepIndex = 1U,
        .edgeSlotCount = 4U,
        .isExplicitZero = false,
        .edgeVolumeFluxesCubicMeters = volumeOne,
        .edgeMassFluxesKilograms = massOne,
        .edgeBulkEnthalpyFluxesJoules = bulkOne,
        .edgeSkinEnthalpyFluxesJoules = skinOne,
    };
    const SurfaceFlowSeamFluxView zeroTwo{
        .canonicalSubstepIndex = 2U,
        .edgeSlotCount = 4U,
        .isExplicitZero = true,
    };
    const std::array<SurfaceFlowSeamFluxView, 2U> validBatch{viewOne, zeroTwo};
    if (!history.validateAppendViewBatch(validBatch).has_value() || !history.empty()) {
        std::fprintf(stderr, "[FAIL] frameArena: validateAppendViewBatch failed or mutated history\n");
        return false;
    }
    if (!history.appendViewChecked(viewOne).has_value() || !history.appendViewChecked(zeroTwo).has_value()) {
        std::fprintf(stderr, "[FAIL] frameArena: appendViewChecked failed after valid batch pre-check\n");
        return false;
    }

    // Idempotent duplicate of substep 1 + fresh substep 3 must pass.
    const SurfaceFlowSeamFluxView zeroThree{
        .canonicalSubstepIndex = 3U,
        .edgeSlotCount = 4U,
        .isExplicitZero = true,
    };
    const std::array<SurfaceFlowSeamFluxView, 2U> idempotentAndFresh{viewOne, zeroThree};
    if (!history.validateAppendViewBatch(idempotentAndFresh).has_value()) {
        std::fprintf(stderr, "[FAIL] frameArena: idempotent duplicate + fresh view rejected\n");
        return false;
    }

    // Conflicting substep 1 payload must fail with zero mutation.
    const std::array<double, 4U> conflictingVolume{99.0, 2.0, -0.5, 0.0};
    SurfaceFlowSeamFluxView conflictingOne = viewOne;
    conflictingOne.edgeVolumeFluxesCubicMeters = conflictingVolume;
    const std::array<SurfaceFlowSeamFluxView, 1U> conflictingBatch{conflictingOne};
    if (history.validateAppendViewBatch(conflictingBatch).has_value()) {
        std::fprintf(stderr, "[FAIL] frameArena: conflicting seam flux batch was not rejected\n");
        return false;
    }

    // Non-finite payload must fail cleanly.
    const std::array<double, 4U> nonFiniteVolume{std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0, 0.0};
    SurfaceFlowSeamFluxView nonFiniteThree = viewOne;
    nonFiniteThree.canonicalSubstepIndex = 3U;
    nonFiniteThree.edgeVolumeFluxesCubicMeters = nonFiniteVolume;
    const std::array<SurfaceFlowSeamFluxView, 1U> nonFiniteBatch{nonFiniteThree};
    if (history.validateAppendViewBatch(nonFiniteBatch).has_value()) {
        std::fprintf(stderr, "[FAIL] frameArena: non-finite seam flux batch was not rejected\n");
        return false;
    }

    // Exceeding maximumRecordCount (3) with 2 fresh substeps must fail cleanly.
    const SurfaceFlowSeamFluxView zeroFour{
        .canonicalSubstepIndex = 4U,
        .edgeSlotCount = 4U,
        .isExplicitZero = true,
    };
    const std::array<SurfaceFlowSeamFluxView, 2U> limitExceedingBatch{zeroThree, zeroFour};
    if (history.validateAppendViewBatch(limitExceedingBatch).has_value() || history.size() != 2U) {
        std::fprintf(stderr, "[FAIL] frameArena: record limit batch not rejected or mutated state\n");
        return false;
    }
    return true;
}

} // namespace

bool checkFrameArenaConcurrencyAndHotPathAudit() {
    return checkParallelWorkerScratchIsolation() && checkPerFrameResetLifecycle() &&
           checkSurfaceFlowFixedKeysAndSeamBatchValidation();
}

} // namespace derivean::engine::test
