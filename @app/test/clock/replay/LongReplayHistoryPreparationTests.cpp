#include "clock/replay/BudgetedReplayScenarios.hpp"

#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace derivean::application::test::replay_contract {

bool verifyLongReplayHistoryPreparation() {
    // Regression G (#130 review P3): Long replay history preparation must reject the synchronous
    // single-frame fast path in O(1) without scanning all remaining committedSimulationEvents.
    constexpr std::uint64_t kLongHistoryEventCount = 8'000'000ULL;
    render::simulation::GpuSimulationResources emptyResources{};
    render::simulation::SurfaceRegionPersistenceState longHistoryPersistence{};
    render::simulation::appendCommittedSimulationEventRun(
        longHistoryPersistence.committedSimulationEvents,
        render::simulation::CommittedSimulationEvent{0.0, 1.0 / 60.0, false},
        kLongHistoryEventCount
    );
    engine::world::SimulationWorldState longHistoryWorld = engine::world::createInitialSimulationWorld(42ULL);
    longHistoryWorld.isSimulationPaused = true;

    double worstPrepareMilliseconds = 0.0;
    for (int trialIndex = 0; trialIndex < 5; ++trialIndex) {
        const auto prepareStart = std::chrono::steady_clock::now();
        render::simulation::queueOrCompleteSurfaceReplay(
            emptyResources,
            longHistoryPersistence,
            longHistoryWorld,
            longHistoryWorld.surfaceAnchor,
            0ULL,
            kLongHistoryEventCount,
            {},
            false
        );
        const double prepareMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - prepareStart).count();
        worstPrepareMilliseconds = std::max(worstPrepareMilliseconds, prepareMilliseconds);
    }
    const bool queuedBudgetedReplay =
        longHistoryPersistence.replayState.isActive &&
        longHistoryPersistence.replayState.replayEventCursor == 0ULL &&
        longHistoryWorld.pendingSurfaceTransition.isReplayInProgress &&
        longHistoryWorld.activeViewMode == engine::camera::ViewMode::OrbitalGlobe;
    if (!queuedBudgetedReplay || worstPrepareMilliseconds > 0.25) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#130 O(1) long-history replay prep): queued=%d worstMs=%.4f ms (events=%llu)\n",
            queuedBudgetedReplay ? 1 : 0,
            worstPrepareMilliseconds,
            static_cast<unsigned long long>(kLongHistoryEventCount)
        );
        return false;
    }
    std::printf(
        "[test-gpu] #130 O(1) long-history replay prep: events=%llu worst=%.4f ms\n",
        static_cast<unsigned long long>(kLongHistoryEventCount),
        worstPrepareMilliseconds
    );
    return true;
}

} // namespace derivean::application::test::replay_contract
