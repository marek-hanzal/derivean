#include "gpu/type/GpuSurfaceCellState.hpp"
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "ShiftHistoryRollbackTests.hpp"

#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "surface/landing/fn/PreparePendingSurfaceTransition.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "math/type/Vector3Double.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {
namespace {

namespace renderer = render::simulation;
using engine::camera::ViewMode;
using engine::world::SimulationWorldState;

constexpr std::size_t shiftsBeforeCompaction = 63U;
// Move one D3 cell beyond the domain width so each accepted shift fully replaces its outer grid.
constexpr float shiftDistanceMeters =
    engine::gpu::gpuSurfaceDomainSpacingMeters.back() * (engine::gpu::gpuSurfaceDomainDimension + 1U);

struct ShiftHistoryFixture {
    SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    renderer::GpuSimulationResources resources{};
    renderer::SurfaceRegionPersistenceState persistence{};

    ~ShiftHistoryFixture() {
        renderer::discardPendingAsyncSurfaceCacheCapture(resources, persistence);
        renderer::releaseGpuSimulationResources(resources);
    }
};

struct SurfaceReadback {
    engine::voxel::SurfaceAnchor anchor{};
    std::vector<engine::gpu::GpuSurfaceCellState> cells;
    std::array<renderer::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> boundaryLedger{};
};

bool sameDirection(const simulation::math::Vector3Double& first, const simulation::math::Vector3Double& second) {
    return first.coordinateX == second.coordinateX && first.coordinateY == second.coordinateY &&
        first.coordinateZ == second.coordinateZ;
}

bool sameAnchor(const engine::voxel::SurfaceAnchor& first, const engine::voxel::SurfaceAnchor& second) {
    return sameDirection(first.anchorDirection, second.anchorDirection) && sameDirection(first.eastAxis, second.eastAxis) &&
        sameDirection(first.northAxis, second.northAxis) && first.grainOriginEastMeters == second.grainOriginEastMeters &&
        first.grainOriginNorthMeters == second.grainOriginNorthMeters;
}

bool sameSurface(const SurfaceReadback& first, const SurfaceReadback& second) {
    return sameAnchor(first.anchor, second.anchor) && first.cells.size() == engine::gpu::gpuSurfaceTotalCellCount &&
        first.cells.size() == second.cells.size() &&
        std::memcmp(first.cells.data(), second.cells.data(), first.cells.size() * sizeof(first.cells.front())) == 0 &&
        std::memcmp(first.boundaryLedger.data(), second.boundaryLedger.data(), sizeof(first.boundaryLedger)) == 0;
}

bool readSurface(const ShiftHistoryFixture& fixture, SurfaceReadback& output) {
    output.anchor = fixture.world.surfaceAnchor;
    return renderer::downloadActiveSurfaceStates(fixture.resources, output.cells) &&
        renderer::downloadSurfaceBoundaryLedger(fixture.resources, output.boundaryLedger);
}

SDL_GPUCommandBuffer* recordFrame(ShiftHistoryFixture& fixture, double stepSeconds) {
    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(fixture.resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return nullptr;
    }
    if (!renderer::beginFrameSubmission(commandBuffer, fixture.resources, fixture.persistence, fixture.world)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        renderer::trackSubmittedFence(fixture.resources, fixture.persistence, nullptr, false, &fixture.world);
        return nullptr;
    }
    if (stepSeconds > 0.0) {
        engine::world::advanceWorldSimulationClock(fixture.world, stepSeconds);
        ++fixture.world.completedSimulationSteps;
    }
    renderer::dispatchFrameSimulation(commandBuffer, fixture.resources, fixture.persistence, fixture.world, stepSeconds,
        {0.0f, 20.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, false);
    return commandBuffer;
}

bool submitFrame(ShiftHistoryFixture& fixture, double stepSeconds = 0.0) {
    auto* commandBuffer = recordFrame(fixture, stepSeconds);
    if (commandBuffer == nullptr) {
        return false;
    }
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    renderer::trackSubmittedFence(fixture.resources, fixture.persistence, fence, false, &fixture.world);
    return fence != nullptr;
}

bool verifyCancelledShift(ShiftHistoryFixture& fixture) {
    const auto committedHistory = fixture.persistence.activeRegionHistory;
    auto* commandBuffer = recordFrame(fixture, 0.0);
    if (commandBuffer == nullptr) {
        return false;
    }
    const auto& history = fixture.persistence.activeRegionHistory;
    const auto recordedShiftCount = history.appliedShifts.size();
    const bool encodedShift = fixture.world.pendingGpuShiftEastMeters == 0.0;
    const bool cancelled = SDL_CancelGPUCommandBuffer(commandBuffer);
    renderer::trackSubmittedFence(fixture.resources, fixture.persistence, nullptr, false, &fixture.world);
    const bool prefixMatches = history.appliedShifts.size() == committedHistory.appliedShifts.size() &&
        std::equal(history.appliedShifts.begin(), history.appliedShifts.end(), committedHistory.appliedShifts.begin(),
            [](const auto& shift, const auto& committed) {
                return shift.eventIndex == committed.eventIndex && shift.deltaEastMeters == committed.deltaEastMeters &&
                    shift.deltaNorthMeters == committed.deltaNorthMeters && sameAnchor(shift.targetAnchor, committed.targetAnchor);
            });
    const bool originMatches = sameAnchor(history.creationAnchor, committedHistory.creationAnchor) &&
        sameAnchor(history.currentAnchor, committedHistory.currentAnchor) &&
        history.creationEventIndex == committedHistory.creationEventIndex &&
        history.creationElapsedTimeSeconds == committedHistory.creationElapsedTimeSeconds;
    if (!cancelled || !encodedShift || recordedShiftCount != shiftsBeforeCompaction + 1U || !prefixMatches ||
        !originMatches || fixture.world.pendingGpuShiftEastMeters != shiftDistanceMeters) {
        std::fprintf(stderr,
            "[test-gpu] FAILED (#180 cancellation): shift count %zu -> %zu -> %zu, origin restored=%d, queued retry=%.0f m\n",
            committedHistory.appliedShifts.size(), recordedShiftCount, history.appliedShifts.size(),
            originMatches, fixture.world.pendingGpuShiftEastMeters);
        return false;
    }
    return true;
}

bool land(ShiftHistoryFixture& fixture, const simulation::math::Vector3Double& direction) {
    engine::world::switchActiveViewMode(fixture.world, ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(fixture.world, direction);
    renderer::preparePendingSurfaceTransition(fixture.resources, fixture.persistence, fixture.world);
    constexpr std::size_t maximumReplayFrames = 16U;
    for (std::size_t frame = 0; frame < maximumReplayFrames &&
         fixture.world.activeViewMode == ViewMode::OrbitalGlobe; ++frame) {
        if (!submitFrame(fixture)) {
            return false;
        }
        renderer::preparePendingSurfaceTransition(fixture.resources, fixture.persistence, fixture.world);
    }
    return fixture.world.activeViewMode == ViewMode::SurfaceVoxels;
}

bool recordAndReplay(
    const render::device::GraphicsDevice& graphicsDevice,
    bool cancelAtCompaction,
    SurfaceReadback& replayed
) {
    ShiftHistoryFixture fixture;
    if (!renderer::initializeGpuSimulationResources(graphicsDevice, fixture.world, fixture.resources)) {
        return false;
    }
    fixture.world.requiresGpuPlanetReset = false;
    fixture.world.requiresGpuSurfaceReset = false;
    engine::world::switchActiveViewMode(fixture.world, ViewMode::SurfaceVoxels);
    renderer::resetSurfaceRegionPersistence(fixture.persistence, fixture.world, true);
    // One physical tick precedes the paused flight so compaction must also advance the creation event.
    if (!submitFrame(fixture, engine::world::kCanonicalMicroStepSeconds)) {
        return false;
    }
    fixture.world.isSimulationPaused = true;

    for (std::size_t shift = 0; shift < shiftsBeforeCompaction; ++shift) {
        engine::world::moveSurfaceCameraAndReanchor(fixture.world, shiftDistanceMeters, 0.0f, 0.0f);
        if (!submitFrame(fixture) || fixture.world.pendingGpuShiftEastMeters != 0.0) {
            std::fprintf(stderr, "[test-gpu] FAILED (#180 fixture): could not commit shift %zu\n", shift + 1U);
            return false;
        }
    }
    const auto& history = fixture.persistence.activeRegionHistory;
    if (history.appliedShifts.size() != shiftsBeforeCompaction || history.creationEventIndex != 0U) {
        std::fprintf(stderr, "[test-gpu] FAILED (#180 fixture): compaction threshold was not reached from the initial origin\n");
        return false;
    }
    engine::world::moveSurfaceCameraAndReanchor(fixture.world, shiftDistanceMeters, 0.0f, 0.0f);
    if (cancelAtCompaction && !verifyCancelledShift(fixture)) {
        return false;
    }
    if (!submitFrame(fixture) || fixture.world.pendingGpuShiftEastMeters != 0.0 ||
        history.appliedShifts.size() != engine::gpu::gpuSurfaceDomainCount || history.creationEventIndex != 1U) {
        std::fprintf(stderr, "[test-gpu] FAILED (#180 commit): retained %zu shifts, creation event %llu\n",
            history.appliedShifts.size(), static_cast<unsigned long long>(history.creationEventIndex));
        return false;
    }

    SurfaceReadback committed;
    if (!readSurface(fixture, committed)) {
        return false;
    }
    constexpr std::array<simulation::math::Vector3Double, 5> evictionDirections = {{
        {1.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, -1.0, 0.0}, {0.0, 0.0, 1.0}
    }};
    for (const auto& direction : evictionDirections) {
        if (!land(fixture, direction)) {
            return false;
        }
    }
    renderer::advancePendingAsyncSurfaceCacheCapture(fixture.resources, fixture.persistence, true);
    const auto& endpoint = committed.anchor.anchorDirection;
    const auto belongsToEndpoint = [&](const auto& cached) {
        return sameDirection(cached.surfaceAnchor.anchorDirection, endpoint);
    };
    if (std::any_of(fixture.persistence.surfaceRegionCache.begin(), fixture.persistence.surfaceRegionCache.end(),
            belongsToEndpoint) || !land(fixture, endpoint) || !readSurface(fixture, replayed) ||
        !sameSurface(committed, replayed)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#180 replay): eviction return changed cells, anchor, or boundary ledger\n");
        return false;
    }
    return true;
}

} // namespace

bool verifyShiftHistoryFrameRollback(const render::device::GraphicsDevice& graphicsDevice) {
    SurfaceReadback retried;
    SurfaceReadback uninterrupted;
    const bool matches = recordAndReplay(graphicsDevice, true, retried) &&
        recordAndReplay(graphicsDevice, false, uninterrupted) && sameSurface(retried, uninterrupted);
    std::fprintf(matches ? stdout : stderr,
        "[test-gpu] #180 cancelled threshold shift, retry, and eviction replay vs. uninterrupted run: %s\n",
        matches ? "PASS" : "FAIL");
    return matches;
}

} // namespace derivean::application::test
