#include "desktop/fn/DesktopFramePacing.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "thermal-globe/fn/PackGlobeVisualRecords.hpp"
#include "thermal-globe/fn/ResolveGlobeVisualUploadSpan.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include <SDL3/SDL.h>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace derivean::application::test {
namespace {

bool verifyFramePacingContract() {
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
                                   startClock + runningSnapshotUiRedrawInterval, startClock, true);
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

bool verifyPrePackedVisualParity(const engine::planetRun::Snapshot& snapshot) {
    using engine::camera::OrbitalDiagnosticOverlayMode;
    using engine::camera::VectorOverlayMode;
    const render::world::PlanetSurfaceMapBuildOptions options{
        .buildAllDiagnosticLayers = true,
        .fastOrbitalLivePlayback = false,
        .activeOverlayMode = OrbitalDiagnosticOverlayMode::Elevation,
        .activeVectorOverlayMode = VectorOverlayMode::PlateVelocity,
        .showEdgeOverlay = true,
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
        *builtMap, options.activeOverlayMode, options.activeVectorOverlayMode, options.showEdgeOverlay, scratchCells,
        scratchEdges);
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
    return true;
}

bool verifyFastGenerationDecouplingWithGraphics(render::device::GraphicsDevice& graphics) {
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphics, 1280, 720, 1.0f, false, false)) {
        return false;
    }
    DesktopScene scene;
    desktop.bindPlanet(scene.planet);

    auto finish = [&](bool result) {
        scene.releaseRenderResources();
        return result;
    };

    if (!scene.planet.fastGenerationMode()) {
        std::fprintf(stderr, "[fast-decouple-test] Expected fastGenerationMode enabled by default.\n");
        return finish(false);
    }

    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet) ||
        !drawTestFrame(graphics, desktop, scene)) {
        return finish(false);
    }

    const auto initialStatus = scene.planet.read();
    if (!initialStatus.snapshot || !verifyPrePackedVisualParity(*initialStatus.snapshot)) {
        return finish(false);
    }

    auto* fastButton = desktop.document()->GetElementById("fastGeneration");
    if (!fastButton || !fastButton->IsVisible(true) || !fastButton->IsClassSet("chosen") ||
        fastButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[fast-decouple-test] Expected #fastGeneration visible and chosen by default.\n");
        return finish(false);
    }
    if (!scene.prepared || !scene.prepared->surfaceMap || !scene.prepared->surfaceMap->allDiagnosticLayersBuilt) {
        std::fprintf(stderr, "[fast-decouple-test] Expected complete Step 0 map before running.\n");
        return finish(false);
    }
    const std::uint64_t stepZeroBuildSerial = scene.prepared->surfaceMap->buildSerial;

    if (!scene.planet.runTo(4568U)) {
        return finish(false);
    }

    const auto stepDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    PresentedFrame runningFrame;
    while (std::chrono::steady_clock::now() < stepDeadline) {
        static_cast<void>(scene.planet.rotate(0.02, 0.0));
        if (drawDesktop(graphics, desktop, &runningFrame, &scene) != DesktopFrameResult::Complete) {
            return finish(false);
        }
        const auto current = scene.planet.read();
        if (current.snapshot && current.snapshot->sample->time.step >= 8U) {
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(8));
    }

    // Switching to an already-built diagnostic layer in Fast mode stays instant without triggering a rebuild.
    if (!scene.planet.setLayer(engine::planetView::Layer::elevation) ||
        drawDesktop(graphics, desktop, &runningFrame, &scene) != DesktopFrameResult::Complete) {
        return finish(false);
    }
    if (scene.planet.hasMapPreparationInFlight() || !scene.prepared || !scene.prepared->surfaceMap ||
        scene.prepared->surfaceMap->buildSerial != stepZeroBuildSerial) {
        std::fprintf(stderr, "[fast-decouple-test] Fast mode unexpectedly triggered live map rebuild while running.\n");
        return finish(false);
    }
    static_cast<void>(scene.planet.setLayer(engine::planetView::Layer::natural));

    // Toggle Fast OFF via F key (and ensure key-repeat is ignored) -> live preview map rebuilds while running.
    sendKeyDown(desktop, SDLK_F, SDL_KMOD_NONE, SDL_SCANCODE_F, 0U, true);
    if (!scene.planet.fastGenerationMode()) {
        std::fprintf(stderr, "[fast-decouple-test] Key-repeat F unexpectedly toggled fastGenerationMode.\n");
        return finish(false);
    }
    sendKeyDown(desktop, SDLK_F, SDL_KMOD_NONE, SDL_SCANCODE_F, 0U, false);
    if (scene.planet.fastGenerationMode()) {
        std::fprintf(stderr, "[fast-decouple-test] F key did not toggle fastGenerationMode OFF.\n");
        return finish(false);
    }

    bool livePreviewUpdated = false;
    const auto previewDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (std::chrono::steady_clock::now() < previewDeadline) {
        if (drawDesktop(graphics, desktop, &runningFrame, &scene) != DesktopFrameResult::Complete) {
            return finish(false);
        }
        if (scene.prepared && scene.prepared->surfaceMap &&
            scene.prepared->surfaceMap->buildSerial != stepZeroBuildSerial) {
            livePreviewUpdated = true;
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(15));
    }
    if (!livePreviewUpdated || fastButton->IsClassSet("chosen")) {
        std::fprintf(stderr, "[fast-decouple-test] Turning Fast OFF did not resume live preview map updates.\n");
        return finish(false);
    }

    // Click #fastGeneration button back ON, pause, and verify immediate exact map + POI upgrade.
    const auto fastBounds = readElementBoundsLogical(desktop, "fastGeneration");
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, fastBounds.left + fastBounds.width * 0.5f,
                    fastBounds.top + fastBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, fastBounds.left + fastBounds.width * 0.5f,
                    fastBounds.top + fastBounds.height * 0.5f);
    if (!scene.planet.fastGenerationMode()) {
        std::fprintf(stderr, "[fast-decouple-test] Clicking #fastGeneration did not toggle Fast back ON.\n");
        return finish(false);
    }

    if (!scene.planet.pause() || !waitPlanetReady(scene.planet) || !drawTestFrame(graphics, desktop, scene)) {
        return finish(false);
    }
    const auto pausedStatus = scene.planet.read();
    const bool upgradedOnPause =
        pausedStatus.snapshot != nullptr && scene.prepared != nullptr && scene.prepared->surfaceMap != nullptr &&
        scene.prepared->surfaceMap->visualRevision == pausedStatus.snapshot->revision() &&
        scene.prepared->surfaceMap->allDiagnosticLayersBuilt && scene.prepared->surfaceMap->hasFullProcessRelief &&
        scene.prepared->pointOfInterestCatalog != nullptr && fastButton->IsClassSet("chosen");
    if (!upgradedOnPause) {
        std::fprintf(stderr, "[fast-decouple-test] Pausing in Fast mode did not upgrade to exact full map + POIs.\n");
        return finish(false);
    }
    std::printf("[fast-decouple-test] pacing=1 prePackParity=1 fastHold=1 liveToggle=1 pauseUpgrade=1\n");
    return finish(true);
}

} // namespace

bool verifyFastGenerationDecoupling() {
    if (!verifyFramePacingContract()) {
        return false;
    }
    bool passed = false;
    if (SDL_Window* hiddenWindow = SDL_CreateWindow("DeRivean Fast Decouple Test", 1280, 720, SDL_WINDOW_HIDDEN)) {
        render::device::GraphicsDevice graphics;
        if (graphics.initialize(hiddenWindow)) {
            passed = verifyFastGenerationDecouplingWithGraphics(graphics);
            graphics.shutdown();
        }
        SDL_DestroyWindow(hiddenWindow);
    }
    return passed;
}

} // namespace derivean::application::test
