// Cohesive UI validation and notice lifecycle test (~230 lines): disabled button states, storage notices,
// silent empty-space clicks, horizontal #feedback banner geometry, click/timeout dismissal, and surface HUD depth.
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/SurfaceWaterHudContractTestHelper.hpp"

#include "planet/service/PlanetControl.hpp"
#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Elements/ElementFormControlInput.h>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <format>

namespace derivean::application::test {

bool verifyDisabledStatesAndNotices(render::device::GraphicsDevice& graphics) {
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphics, 640, 360, 1.0f, true, false)) {
        return false;
    }
    DesktopScene scene;
    const auto isolatedStoragePath =
        std::filesystem::temp_directory_path() /
        std::format("derivean_ui_notices_storage_{}",
                    static_cast<long long>(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(isolatedStoragePath);
    scene.planet.setStorageDirectoryOverride(isolatedStoragePath);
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

    // 1. Live disabled validation for merged #playback Run/Pause button via real keyboard/text input events.
    auto* playbackButton = desktop.document()->GetElementById("playback");
    if (!playbackButton || !playbackButton->IsClassSet("inactive") ||
        desktop.document()->GetElementById("runTo") != nullptr ||
        desktop.document()->GetElementById("depthControls") != nullptr) {
        std::fprintf(stderr,
                     "[ui-test] Expected merged #playback inactive initially and #runTo/#depthControls removed.\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "10");
    if (playbackButton->IsClassSet("inactive")) {
        auto* destinationInput =
            static_cast<Rml::ElementFormControlInput*>(desktop.document()->GetElementById("destination"));
        std::fprintf(
            stderr,
            "[ui-test] Expected #playback active for valid target step 10 (value='%s' phase=%d step=%llu/%llu).\n",
            destinationInput->GetValue().c_str(), static_cast<int>(scene.planet.read().phase),
            static_cast<unsigned long long>(scene.planet.read().snapshot->sample->time.step),
            static_cast<unsigned long long>(scene.planet.read().configuration.stepCount));
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "99");
    if (playbackButton->IsClassSet("inactive")) {
        std::fprintf(stderr,
                     "[ui-test] Expected #playback active for target step 99 (clamped to maximum on launch).\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "999999999999999999999999");
    if (playbackButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #playback active for overflowing digit target step.\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "abc");
    if (!playbackButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #playback inactive for non-numeric destination.\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "");
    if (!playbackButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #playback inactive for empty destination.\n");
        scene.releaseRenderResources();
        return false;
    }
    desktop.document()->Focus();

    // 2. Save/Load controls enable once committed state is available and round-trip cleanly into isolated storage.
    if (desktop.document()->GetElementById("savePlanet") != nullptr ||
        desktop.document()->GetElementById("menuSavePlanet")->IsClassSet("inactive") ||
        !desktop.document()->GetElementById("loadPlanet")->IsClassSet("inactive") ||
        !desktop.document()->GetElementById("menuLoadPlanet")->IsClassSet("inactive")) {
        std::fprintf(stderr,
                     "[ui-test] Expected #menuSavePlanet active on committed planet and Load buttons inactive while "
                     "storage is empty.\n");
        scene.releaseRenderResources();
        std::error_code removeError;
        std::filesystem::remove_all(isolatedStoragePath, removeError);
        return false;
    }
    if (!scene.planet.savePlanet().has_value() || !scene.planet.loadPlanet().has_value() ||
        !drawTestFrame(graphics, desktop, scene) ||
        desktop.document()->GetElementById("loadPlanet")->IsClassSet("inactive") ||
        desktop.document()->GetElementById("menuLoadPlanet")->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected Save/Load round-trip to succeed and activate Load buttons.\n");
        scene.releaseRenderResources();
        std::error_code removeError;
        std::filesystem::remove_all(isolatedStoragePath, removeError);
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
    if (!scene.planet.pause() || !waitPlanetReady(scene.planet) || !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }

    // 4. Launching a target above stepCount via clicking merged #playback clamps #destination to stepCount and drops
    //    focus.
    replaceFieldText(desktop, "destination", "99");
    const auto playbackBounds = readElementBoundsLogical(desktop, "playback");
    const float playbackCenterX = playbackBounds.left + playbackBounds.width * 0.5f;
    const float playbackCenterY = playbackBounds.top + playbackBounds.height * 0.5f;
    sendMouseMotion(desktop, playbackCenterX, playbackCenterY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, playbackCenterX, playbackCenterY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, playbackCenterX, playbackCenterY);
    sendTextInput(desktop, "xyz");
    if (desktop.document()->GetContext()->GetFocusElement() == destinationInput ||
        destinationInput->GetValue() != "50" || scene.planet.read().targetStep != 50U) {
        std::fprintf(stderr,
                     "[ui-test] Expected clicking #playback with 99 to clamp to 50 and drop focus (value='%s' "
                     "target=%llu).\n",
                     destinationInput->GetValue().c_str(),
                     static_cast<unsigned long long>(scene.planet.read().targetStep));
        scene.releaseRenderResources();
        return false;
    }
    if (!scene.planet.pause()) {
        scene.releaseRenderResources();
        return false;
    }
    static_cast<void>(waitPlanetReady(scene.planet));

    const bool surfaceWaterHudAccurate = verifyDryCoastalLandVsOceanHudContract(desktop, scene);
    scene.releaseRenderResources();
    std::error_code removeError;
    std::filesystem::remove_all(isolatedStoragePath, removeError);
    return surfaceWaterHudAccurate;
}

} // namespace derivean::application::test
