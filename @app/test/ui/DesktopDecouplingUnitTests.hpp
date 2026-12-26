#pragma once

#include "desktop/fn/DesktopFramePacing.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet/service/PlanetMapPreparationWorker.hpp"
#include "thermal-globe/fn/PackGlobeVisualRecords.hpp"
#include "thermal-globe/fn/ResolveGlobeVisualUploadView.hpp"

#include <chrono>
#include <cstdio>
#include <cstring>
#include <memory>
#include <thread>
#include <vector>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyFramePacingContract() {
    using engine::planetRun::Phase;
    auto firstSnapshot = std::make_shared<engine::planetRun::Snapshot>();
    auto secondSnapshot = std::make_shared<engine::planetRun::Snapshot>();

    PlanetFrame prepared{};
    prepared.status.runIdentity = 1U;
    prepared.status.phase = Phase::running;
    prepared.status.targetStep = 4568U;
    prepared.status.snapshot = firstSnapshot;
    prepared.fastGenerationMode = true;

    auto current = prepared.status;
    current.snapshot = secondSnapshot;

    const auto startClock = std::chrono::steady_clock::now();
    const auto deferred =
        evaluateDesktopFramePacing(&prepared, current, prepared.view, true, 0U, false, false, false, false,
                                   startClock + std::chrono::milliseconds(50), startClock, true);
    if (deferred.shouldRedraw || !deferred.runningSnapshotDeferred || deferred.deferredWaitMilliseconds < 1 ||
        deferred.deferredWaitMilliseconds > 16) {
        std::fprintf(stderr, "[fast-decouple-test] Expected running snapshot-only advance at 50 ms to defer.\n");
        return false;
    }

    const auto elapsedTick =
        evaluateDesktopFramePacing(&prepared, current, prepared.view, true, 0U, false, false, false, false,
                                   startClock + runningSnapshotRedrawInterval, startClock, true);
    if (!elapsedTick.shouldRedraw || elapsedTick.runningSnapshotDeferred) {
        std::fprintf(stderr, "[fast-decouple-test] Expected running snapshot redraw at 250 ms interval.\n");
        return false;
    }

    auto rotatedView = prepared.view;
    rotatedView.longitudeRadians += 0.1;
    const auto interactiveOrbit =
        evaluateDesktopFramePacing(&prepared, current, rotatedView, true, 0U, false, false, false, false,
                                   startClock + std::chrono::milliseconds(1), startClock, true);
    if (!interactiveOrbit.shouldRedraw || interactiveOrbit.runningSnapshotDeferred) {
        std::fprintf(stderr, "[fast-decouple-test] Expected interactive camera change to redraw with 0 ms delay.\n");
        return false;
    }

    const auto toggledFast =
        evaluateDesktopFramePacing(&prepared, current, prepared.view, false, 0U, false, false, false, false,
                                   startClock + std::chrono::milliseconds(1), startClock, true);
    if (!toggledFast.shouldRedraw) {
        std::fprintf(stderr, "[fast-decouple-test] Expected Fast toggle to redraw immediately.\n");
        return false;
    }

    auto pausingStatus = current;
    pausingStatus.phase = Phase::pauseRequested;
    const auto pauseTransition =
        evaluateDesktopFramePacing(&prepared, pausingStatus, prepared.view, true, 0U, false, false, false, false,
                                   startClock + std::chrono::milliseconds(1), startClock, true);
    if (!pauseTransition.shouldRedraw) {
        std::fprintf(stderr, "[fast-decouple-test] Expected pause transition to redraw immediately.\n");
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyPrePackedVisualParity(const engine::planetRun::Snapshot& snapshot) {
    using engine::camera::OrbitalDiagnosticOverlayMode;
    using engine::camera::VectorOverlayMode;
    const render::world::PlanetSurfaceMapBuildOptions options{
        .buildAllDiagnosticLayers = true,
        .fastOrbitalLivePlayback = false,
        .activeOverlayMode = OrbitalDiagnosticOverlayMode::Elevation,
        .activeVectorOverlayMode = VectorOverlayMode::PlateVelocity,
        .showEdgeOverlay = false,
    };
    const auto builtMap = render::world::buildPlanetSurfaceMap(snapshot, nullptr, options);
    if (!builtMap || !builtMap->prePackedVisuals) {
        std::fprintf(stderr, "[fast-decouple-test] buildPlanetSurfaceMap did not populate prePackedVisuals.\n");
        return false;
    }

    std::vector<render::world::GlobeCellVisualRecord> expectedCells;
    std::vector<render::world::GlobeEdgeOverlayRecord> expectedEdges;
    render::world::packGlobeVisualRecords(*builtMap, options.activeOverlayMode, options.activeVectorOverlayMode,
                                          options.showEdgeOverlay, expectedCells, expectedEdges);
    const auto& prePacked = *builtMap->prePackedVisuals;
    if (prePacked.cellVisuals.size() != expectedCells.size() || prePacked.edgeOverlays.size() != expectedEdges.size() ||
        std::memcmp(prePacked.cellVisuals.data(), expectedCells.data(),
                    expectedCells.size() * sizeof(render::world::GlobeCellVisualRecord)) != 0 ||
        std::memcmp(prePacked.edgeOverlays.data(), expectedEdges.data(),
                    expectedEdges.size() * sizeof(render::world::GlobeEdgeOverlayRecord)) != 0) {
        std::fprintf(stderr, "[fast-decouple-test] prePackedVisuals differed from packGlobeVisualRecords.\n");
        return false;
    }

    std::vector<render::world::GlobeCellVisualRecord> scratchCells;
    std::vector<render::world::GlobeEdgeOverlayRecord> scratchEdges;
    const auto zeroCopyView = render::world::resolveGlobeVisualUploadView(
        *builtMap, options.activeOverlayMode, options.activeVectorOverlayMode, false, scratchCells, scratchEdges);
    if (zeroCopyView.cellVisuals.data() != prePacked.cellVisuals.data() ||
        zeroCopyView.edgeOverlays.data() != prePacked.edgeOverlays.data()) {
        std::fprintf(stderr, "[fast-decouple-test] Expected zero-copy prePackedVisuals span on matching mode.\n");
        return false;
    }

    const auto fallbackView =
        render::world::resolveGlobeVisualUploadView(*builtMap, OrbitalDiagnosticOverlayMode::Temperature,
                                                    VectorOverlayMode::None, false, scratchCells, scratchEdges);
    if (fallbackView.cellVisuals.data() != scratchCells.data() ||
        fallbackView.cellVisuals.size() != expectedCells.size()) {
        std::fprintf(stderr, "[fast-decouple-test] Expected on-demand scratch fallback on overlay switch.\n");
        return false;
    }

    // Synthetic map without prePackedVisuals must fall back cleanly to scratch buffers.
    auto syntheticMap = *builtMap;
    syntheticMap.prePackedVisuals.reset();
    const auto syntheticView = render::world::resolveGlobeVisualUploadView(
        syntheticMap, options.activeOverlayMode, options.activeVectorOverlayMode, false, scratchCells, scratchEdges);
    if (syntheticView.cellVisuals.data() != scratchCells.data() ||
        syntheticView.cellVisuals.size() != expectedCells.size()) {
        std::fprintf(stderr, "[fast-decouple-test] Synthetic map without prePackedVisuals failed fallback.\n");
        return false;
    }

    // Edge-buffer length validation: populated edge overlays with undersized prePacked edge buffer must fall back.
    const std::size_t edgeCount = builtMap->grid ? builtMap->grid->edges.size() : 0U;
    if (edgeCount > 1U) {
        auto mutatedMap = *builtMap;
        mutatedMap.edgeOverlayColorsAndWeights.assign(edgeCount, glm::vec4{1.0f, 0.5f, 0.25f, 0.8f});
        auto undersizedPrePacked = std::make_shared<render::world::PrePackedGlobeVisuals>(prePacked);
        undersizedPrePacked->showEdgeOverlay = true;
        undersizedPrePacked->edgeOverlays.assign(1U, render::world::GlobeEdgeOverlayRecord{glm::vec4{0.0f}});
        mutatedMap.prePackedVisuals = std::move(undersizedPrePacked);
        const auto edgeFallbackView = render::world::resolveGlobeVisualUploadView(
            mutatedMap, options.activeOverlayMode, options.activeVectorOverlayMode, true, scratchCells, scratchEdges);
        if (edgeFallbackView.edgeOverlays.data() != scratchEdges.data() ||
            edgeFallbackView.edgeOverlays.size() != edgeCount) {
            std::fprintf(stderr, "[fast-decouple-test] Undersized prePacked edge buffer was not rejected.\n");
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool verifyThrottledWorkerImmediateShutdown(
    const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot) {
    if (!snapshot) {
        return false;
    }
    const render::world::PlanetSurfaceMapBuildOptions liveOptions{
        .buildAllDiagnosticLayers = false,
        .fastOrbitalLivePlayback = true,
        .activeOverlayMode = engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface,
        .activeVectorOverlayMode = engine::camera::VectorOverlayMode::None,
        .showEdgeOverlay = false,
    };
    auto worker = std::make_unique<PlanetMapPreparationWorker>();
    worker->requestLatest(1U, 1U, 42U, snapshot, liveOptions);
    const auto waitDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    while (!worker->hasCompletedNewerThan(1U, 0U, 0U, false) && std::chrono::steady_clock::now() < waitDeadline) {
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    if (!worker->hasCompletedNewerThan(1U, 0U, 0U, false)) {
        std::fprintf(stderr,
                     "[fast-decouple-test] Initial live worker build did not complete before shutdown check.\n");
        return false;
    }
    // Enqueue a second live request inside the 500 ms throttle window and ensure destruction exits immediately.
    worker->requestLatest(1U, 2U, 42U, snapshot, liveOptions);
    std::this_thread::sleep_for(std::chrono::milliseconds(10));
    const auto shutdownStarted = std::chrono::steady_clock::now();
    worker.reset();
    const double shutdownMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - shutdownStarted).count();
    if (shutdownMilliseconds > 150.0) {
        std::fprintf(stderr,
                     "[fast-decouple-test] Throttled worker shutdown stalled for %.1f ms (expected < 150 ms).\n",
                     shutdownMilliseconds);
        return false;
    }
    return true;
}

} // namespace derivean::application::test
