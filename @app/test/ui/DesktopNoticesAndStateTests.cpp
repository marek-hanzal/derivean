// Cohesive UI validation and notice lifecycle test (~230 lines): disabled button states, storage notices,
// silent empty-space clicks, horizontal #feedback banner geometry, click/timeout dismissal, and surface HUD depth.
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/SurfaceWaterHudContractTestHelper.hpp"

#include <RmlUi/Core/Elements/ElementFormControlInput.h>
#include <cstdio>

namespace derivean::application::test {

bool verifyDisabledStatesAndNotices(render::device::GraphicsDevice& graphics) {
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphics, 640, 360, 1.0f, true, false)) {
        return false;
    }
    DesktopScene scene;
    scene.planet.showInspector(true);
    desktop.bindPlanet(scene.planet);

    engine::planetRun::Configuration configuration{};
    configuration.seed = 11U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 50U;
    configuration.targetStep = 0U;
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet) ||
        !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }

    // 1. Live disabled validation for #runTo and #applyDepth via real keyboard/text input events.
    auto* runToButton = desktop.document()->GetElementById("runTo");
    auto* applyDepthButton = desktop.document()->GetElementById("applyDepth");
    if (!runToButton->IsClassSet("inactive") || !applyDepthButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #runTo and #applyDepth inactive initially.\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "10");
    if (runToButton->IsClassSet("inactive")) {
        auto* destinationInput =
            static_cast<Rml::ElementFormControlInput*>(desktop.document()->GetElementById("destination"));
        std::fprintf(
            stderr, "[ui-test] Expected #runTo active for valid target step 10 (value='%s' phase=%d step=%llu/%llu).\n",
            destinationInput->GetValue().c_str(), static_cast<int>(scene.planet.read().phase),
            static_cast<unsigned long long>(scene.planet.read().snapshot->sample->time.step),
            static_cast<unsigned long long>(scene.planet.read().configuration.stepCount));
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "99");
    if (runToButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #runTo active for target step 99 (clamped to maximum on launch).\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "999999999999999999999999");
    if (runToButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #runTo active for overflowing digit target step.\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "abc");
    if (!runToButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #runTo inactive for non-numeric destination.\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "");
    if (!runToButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #runTo inactive for empty destination.\n");
        scene.releaseRenderResources();
        return false;
    }
    // Select planet center so #depthControls and #depth become visible for live input testing.
    if (!scene.planet.pick(0.5, 0.5) || !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "depth", "-5");
    if (!applyDepthButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #applyDepth inactive for negative depth.\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "depth", "250");
    if (applyDepthButton->IsClassSet("inactive")) {
        auto* depthInput = static_cast<Rml::ElementFormControlInput*>(desktop.document()->GetElementById("depth"));
        std::fprintf(stderr, "[ui-test] Expected #applyDepth active for valid depth 250 (value='%s' visible=%d).\n",
                     depthInput->GetValue().c_str(), depthInput->IsVisible(true) ? 1 : 0);
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "depth", "");
    if (!applyDepthButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #applyDepth inactive for empty depth.\n");
        scene.releaseRenderResources();
        return false;
    }
    desktop.document()->Focus();

    // 2. Save/Load controls stay visible and permanently inactive during first-class history migration.
    if (!desktop.document()->GetElementById("savePlanet")->IsClassSet("inactive") ||
        !desktop.document()->GetElementById("loadPlanet")->IsClassSet("inactive") ||
        !desktop.document()->GetElementById("menuSavePlanet")->IsClassSet("inactive") ||
        !desktop.document()->GetElementById("menuLoadPlanet")->IsClassSet("inactive") ||
        scene.planet.savePlanet().has_value() || scene.planet.loadPlanet().has_value()) {
        std::fprintf(stderr, "[ui-test] Expected Save/Load controls permanently inactive and disabled.\n");
        scene.releaseRenderResources();
        return false;
    }

    // Clicking or double-clicking empty space around the globe must silently ignore the click (no #feedback spam).
    const auto viewport = desktop.planetViewport();
    const float density = desktop.displayDensityScale();
    const float emptyX = (static_cast<float>(viewport.x) + 8.0f) / density;
    const float emptyY = (static_cast<float>(viewport.y) + static_cast<float>(viewport.h) - 8.0f) / density;
    auto* feedbackBanner = desktop.document()->GetElementById("feedback");
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, emptyX, emptyY, 1U, 100'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, emptyX, emptyY, 1U, 120'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, emptyX, emptyY, 2U, 200'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, emptyX, emptyY, 2U, 220'000'000U);
    if (feedbackBanner->IsVisible(true) || scene.planet.surfaceActive()) {
        std::fprintf(stderr, "[ui-test] Clicking or double-clicking empty space unexpectedly showed #feedback.\n");
        scene.releaseRenderResources();
        return false;
    }

    // Trigger a real #feedback error via non-advancing target step submit, verify horizontal width >= 300dp &
    // dismisses.
    auto triggerFeedbackError = [&]() {
        replaceFieldText(desktop, "destination", "0");
        sendKeyDown(desktop, SDLK_RETURN);
        desktop.document()->Focus();
    };
    triggerFeedbackError();
    if (!feedbackBanner->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Expected #feedback banner for invalid target step submission.\n");
        scene.releaseRenderResources();
        return false;
    }
    const auto feedbackBounds = readElementBoundsLogical(desktop, "feedback");
    const auto feedbackTextBounds = readElementBoundsLogical(desktop, "feedbackText");
    if (feedbackBounds.width < 300.0f || feedbackBounds.height > feedbackBounds.width ||
        feedbackTextBounds.width < 200.0f) {
        std::fprintf(stderr,
                     "[ui-test] #feedback banner collapsed instead of rendering horizontally (banner=%.1fx%.1f "
                     "text=%.1fx%.1f).\n",
                     feedbackBounds.width, feedbackBounds.height, feedbackTextBounds.width, feedbackTextBounds.height);
        scene.releaseRenderResources();
        return false;
    }
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, feedbackBounds.left + 8.0f,
                    feedbackBounds.top + feedbackBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, feedbackBounds.left + 8.0f,
                    feedbackBounds.top + feedbackBounds.height * 0.5f);
    if (feedbackBanner->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Clicking #feedback banner did not dismiss it.\n");
        scene.releaseRenderResources();
        return false;
    }
    // Re-trigger #feedback, verify clicking its × button dismisses it, then verify 8 s auto-dismiss.
    triggerFeedbackError();
    const auto dismissBounds = readElementBoundsLogical(desktop, "dismissFeedback");
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT,
                    dismissBounds.left + dismissBounds.width * 0.5f, dismissBounds.top + dismissBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT,
                    dismissBounds.left + dismissBounds.width * 0.5f, dismissBounds.top + dismissBounds.height * 0.5f);
    if (feedbackBanner->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Clicking #dismissFeedback button did not dismiss #feedback.\n");
        scene.releaseRenderResources();
        return false;
    }
    triggerFeedbackError();
    const std::uint64_t feedbackBaseNanoseconds = SDL_GetTicksNS();
    if (!feedbackBanner->IsVisible(true) || !desktop.pollNotices(feedbackBaseNanoseconds + 9'000'000'000U) ||
        feedbackBanner->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] #feedback banner did not auto-dismiss after 8 s.\n");
        scene.releaseRenderResources();
        return false;
    }

    // 3. Submitting a valid target via Enter drops focus immediately so subsequent typing cannot mutate #destination.
    auto* destinationInput =
        static_cast<Rml::ElementFormControlInput*>(desktop.document()->GetElementById("destination"));
    replaceFieldText(desktop, "destination", "10");
    sendKeyDown(desktop, SDLK_RETURN);
    sendTextInput(desktop, "xyz");
    if (desktop.document()->GetContext()->GetFocusElement() == destinationInput ||
        destinationInput->GetValue() != "10" || scene.planet.read().targetStep != 10U) {
        std::fprintf(stderr,
                     "[ui-test] Expected Enter in #destination to drop focus and launch target 10 (value='%s' "
                     "target=%llu).\n",
                     destinationInput->GetValue().c_str(),
                     static_cast<unsigned long long>(scene.planet.read().targetStep));
        scene.releaseRenderResources();
        return false;
    }
    static_cast<void>(scene.planet.pause());
    if (!waitPlanetReady(scene.planet) || !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }

    // 4. Launching a target above stepCount via clicking #runTo clamps #destination to stepCount and drops focus.
    replaceFieldText(desktop, "destination", "99");
    const auto runToBounds = readElementBoundsLogical(desktop, "runTo");
    const float runToCenterX = runToBounds.left + runToBounds.width * 0.5f;
    const float runToCenterY = runToBounds.top + runToBounds.height * 0.5f;
    sendMouseMotion(desktop, runToCenterX, runToCenterY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, runToCenterX, runToCenterY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, runToCenterX, runToCenterY);
    sendTextInput(desktop, "xyz");
    if (desktop.document()->GetContext()->GetFocusElement() == destinationInput ||
        destinationInput->GetValue() != "50" || scene.planet.read().targetStep != 50U) {
        std::fprintf(stderr,
                     "[ui-test] Expected clicking #runTo with 99 to clamp to 50 and drop focus (value='%s' "
                     "target=%llu).\n",
                     destinationInput->GetValue().c_str(),
                     static_cast<unsigned long long>(scene.planet.read().targetStep));
        scene.releaseRenderResources();
        return false;
    }
    static_cast<void>(scene.planet.pause());
    static_cast<void>(waitPlanetReady(scene.planet));

    const bool surfaceWaterHudAccurate = verifyDryCoastalLandVsOceanHudContract(desktop, scene);
    scene.releaseRenderResources();
    return surfaceWaterHudAccurate;
}

} // namespace derivean::application::test
