#include "thermal-globe/fn/ResolveGlobeVisualUploadView.hpp"
#include "ui/DesktopDecouplingUnitTests.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include "planet/service/PlanetControl.hpp"
#include <RmlUi/Core/ElementDocument.h>
#include <SDL3/SDL.h>
#include <chrono>
#include <cstdio>
#include <thread>
#include <vector>

namespace derivean::application::test {
namespace {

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
    if (!initialStatus.snapshot || !verifyPrePackedVisualParity(*initialStatus.snapshot) ||
        !verifyThrottledWorkerImmediateShutdown(initialStatus.snapshot)) {
        return finish(false);
    }

    // Enabling Voronoi grid (showGrid=true) must still hit the zero-copy prePackedVisuals path.
    if (!scene.planet.setShowGrid(true) || !drawTestFrame(graphics, desktop, scene) || !scene.prepared ||
        !scene.prepared->surfaceMap || !scene.prepared->surfaceMap->prePackedVisuals) {
        return finish(false);
    }
    {
        std::vector<render::world::GlobeCellVisualRecord> scratchCells;
        std::vector<render::world::GlobeEdgeOverlayRecord> scratchEdges;
        const auto gridView = render::world::resolveGlobeVisualUploadView(
            *scene.prepared->surfaceMap, engine::planetView::toOverlayMode(scene.prepared->view.layer),
            scene.prepared->view.vectorOverlay, false, scratchCells, scratchEdges);
        if (gridView.cellVisuals.data() != scene.prepared->surfaceMap->prePackedVisuals->cellVisuals.data()) {
            std::fprintf(stderr, "[fast-decouple-test] Voronoi grid enabled caused prePackedVisuals miss.\n");
            return finish(false);
        }
    }
    if (!scene.planet.setShowGrid(false)) {
        return finish(false);
    }

    auto* fastButton = desktop.document()->GetElementById("fastGeneration");
    if (!fastButton || !fastButton->IsVisible(true) || !fastButton->IsClassSet("chosen") ||
        fastButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[fast-decouple-test] Expected #fastGeneration visible and chosen by default.\n");
        return finish(false);
    }
    if (!scene.prepared || !scene.prepared->surfaceMap || !scene.prepared->surfaceMap->hasFullProcessRelief) {
        std::fprintf(stderr, "[fast-decouple-test] Expected complete Step 0 map before running.\n");
        return finish(false);
    }
    const std::uint64_t stepZeroBuildSerial = scene.prepared->surfaceMap->buildSerial;

    if (!scene.planet.runTo(4568U)) {
        return finish(false);
    }

    bool reachedStepEight = false;
    const auto stepDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    PresentedFrame runningFrame;
    while (std::chrono::steady_clock::now() < stepDeadline) {
        if (!scene.planet.rotate(0.02, 0.0)) {
            return finish(false);
        }
        if (drawDesktop(graphics, desktop, &runningFrame, &scene) != DesktopFrameResult::Complete) {
            return finish(false);
        }
        const auto current = scene.planet.read();
        if (current.phase == engine::planetRun::Phase::failed) {
            std::fprintf(stderr, "[fast-decouple-test] Planet run failed while advancing in Fast mode.\n");
            return finish(false);
        }
        if (current.snapshot && current.snapshot->sample->time.step >= 8U) {
            reachedStepEight = true;
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(8));
    }
    if (!reachedStepEight) {
        std::fprintf(stderr, "[fast-decouple-test] Timed out waiting for step 8 in Fast mode.\n");
        return finish(false);
    }

    // Staying on the already-built active layer in Fast mode stays instant without triggering a live map rebuild.
    if (!scene.planet.setLayer(engine::planetView::Layer::natural) ||
        drawDesktop(graphics, desktop, &runningFrame, &scene) != DesktopFrameResult::Complete) {
        return finish(false);
    }
    if (scene.planet.hasMapPreparationInFlight() || !scene.prepared || !scene.prepared->surfaceMap ||
        scene.prepared->surfaceMap->buildSerial != stepZeroBuildSerial) {
        std::fprintf(stderr, "[fast-decouple-test] Fast mode unexpectedly triggered live map rebuild while running.\n");
        return finish(false);
    }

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

    // Click #fastGeneration button back ON -> switching to an unbuilt layer on a live-preview map rebuilds on demand.
    const auto fastBounds = readElementBoundsLogical(desktop, "fastGeneration");
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, fastBounds.left + fastBounds.width * 0.5f,
                    fastBounds.top + fastBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, fastBounds.left + fastBounds.width * 0.5f,
                    fastBounds.top + fastBounds.height * 0.5f);
    if (!scene.planet.fastGenerationMode()) {
        std::fprintf(stderr, "[fast-decouple-test] Clicking #fastGeneration did not toggle Fast back ON.\n");
        return finish(false);
    }
    const std::uint64_t livePreviewBuildSerial = scene.prepared->surfaceMap->buildSerial;
    if (!scene.planet.setLayer(engine::planetView::Layer::temperature)) {
        return finish(false);
    }
    bool unbuiltLayerUpdated = false;
    const auto layerDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (std::chrono::steady_clock::now() < layerDeadline) {
        if (drawDesktop(graphics, desktop, &runningFrame, &scene) != DesktopFrameResult::Complete) {
            return finish(false);
        }
        if (scene.prepared && scene.prepared->surfaceMap &&
            scene.prepared->surfaceMap->buildSerial != livePreviewBuildSerial) {
            unbuiltLayerUpdated = true;
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(15));
    }
    if (!unbuiltLayerUpdated) {
        std::fprintf(stderr, "[fast-decouple-test] Switching to unbuilt layer in Fast mode did not refresh.\n");
        return finish(false);
    }
    if (!scene.planet.setLayer(engine::planetView::Layer::natural)) {
        return finish(false);
    }

    // Pause -> verify immediate exact full map + POI upgrade.
    if (!scene.planet.pause() || !waitPlanetReady(scene.planet) || !drawTestFrame(graphics, desktop, scene)) {
        return finish(false);
    }
    const auto pausedStatus = scene.planet.read();
    const bool upgradedOnPause =
        pausedStatus.snapshot != nullptr && scene.prepared != nullptr && scene.prepared->surfaceMap != nullptr &&
        scene.prepared->surfaceMap->visualRevision == pausedStatus.snapshot->revision() &&
        scene.prepared->surfaceMap->hasFullProcessRelief && scene.prepared->pointOfInterestCatalog != nullptr &&
        scene.prepared->archetypeCatalog != nullptr && fastButton->IsClassSet("chosen");
    if (!upgradedOnPause) {
        std::fprintf(stderr, "[fast-decouple-test] Pausing in Fast mode did not upgrade to exact full map + POIs.\n");
        return finish(false);
    }

    // Incomplete Deep Time planet refuses 3D surface entry cleanly; Sandbox unlocks 3D surface immediately so F
    // cycles flashlight and never toggles fastGenerationMode.
    if (scene.planet.enterLocalSurface().has_value() || scene.planet.surfaceActive()) {
        std::fprintf(stderr,
                     "[fast-decouple-test] Incomplete Deep Time planet unexpectedly allowed 3D surface entry.\n");
        return finish(false);
    }
    if (!scene.planet.start(makeFastSandboxTestConfiguration(2U)) || !waitPlanetReady(scene.planet) ||
        !scene.planet.enterLocalSurface() || !drawTestFrame(graphics, desktop, scene)) {
        return finish(false);
    }
    const auto flashlightBefore = scene.planet.surfaceState().flashlightMode;
    sendKeyDown(desktop, SDLK_F, SDL_KMOD_NONE, SDL_SCANCODE_F, 0U, false);
    if (!scene.planet.fastGenerationMode() || scene.planet.surfaceState().flashlightMode == flashlightBefore) {
        std::fprintf(stderr, "[fast-decouple-test] F key in 3D surface toggled Fast or failed to cycle flashlight.\n");
        return finish(false);
    }
    std::printf("[fast-decouple-test] pacing=1 prePackParity=1 shutdown=1 fastHold=1 liveToggle=1 unbuiltLayer=1 "
                "pauseUpgrade=1 surfaceFlashlightF=1\n");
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
