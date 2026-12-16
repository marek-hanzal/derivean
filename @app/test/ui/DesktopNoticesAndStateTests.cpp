// Cohesive UI validation and notice lifecycle test (~275 lines): disabled button states, storage notices,
// silent empty-space clicks, horizontal #feedback banner geometry, and click/timeout dismissal.
#include "ui/DesktopUiTestHelpers.hpp"

#include <RmlUi/Core/Elements/ElementFormControlInput.h>
#include <cstdio>
#include <fstream>

namespace derivean::application::test {

bool verifyDisabledStatesAndNotices(render::device::GraphicsDevice& graphics) {
    TemporaryStorageDirectory storage;
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphics, 640, 360, 1.0f, true, false)) {
        return false;
    }
    DesktopScene scene;
    scene.planet.prepareStorage(storage.directories);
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
    if (!runToButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #runTo inactive for out-of-range target step 99.\n");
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

    // 2. Save planet: #loadPlanet becomes active once saved, and "Planet saved." auto-dismisses at 5 s.
    if (desktop.document()->GetElementById("savePlanet")->IsClassSet("inactive") ||
        !desktop.document()->GetElementById("loadPlanet")->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #savePlanet active and #loadPlanet inactive before save.\n");
        scene.releaseRenderResources();
        return false;
    }
    if (!scene.planet.savePlanet()) {
        scene.releaseRenderResources();
        return false;
    }
    const auto saveOperation = scene.planet.readWithStorage().operation;
    if (!saveOperation || !waitStorageFinished(scene.planet, saveOperation->number) ||
        !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }
    auto* storageNotice = desktop.document()->GetElementById("storageNotice");
    if (!scene.planet.hasSavedPlanet() || desktop.document()->GetElementById("loadPlanet")->IsClassSet("inactive") ||
        !storageNotice->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Expected #loadPlanet active and save notice visible after save.\n");
        scene.releaseRenderResources();
        return false;
    }
    const std::uint64_t baseNanoseconds = SDL_GetTicksNS();
    if (desktop.pollNotices(baseNanoseconds + 3'000'000'000U) || !storageNotice->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Info notice dismissed prematurely before 5 s.\n");
        scene.releaseRenderResources();
        return false;
    }
    if (!desktop.pollNotices(baseNanoseconds + 6'000'000'000U) || storageNotice->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Info notice did not auto-dismiss after 5 s.\n");
        scene.releaseRenderResources();
        return false;
    }

    // 3. Storage error banner dismisses immediately on click and never reappears on new planet creation.
    const auto defaultSlot = storage.rootDirectory / "planet.drvplanet";
    {
        std::ofstream corrupt(defaultSlot, std::ios::binary | std::ios::trunc);
        corrupt << "corrupted-planet-bytes";
    }
    if (!scene.planet.loadPlanet()) {
        scene.releaseRenderResources();
        return false;
    }
    const auto failedLoad = scene.planet.readWithStorage().operation;
    if (!failedLoad || !waitStorageFinished(scene.planet, failedLoad->number) ||
        !drawTestFrame(graphics, desktop, scene) || !storageNotice->IsVisible(true) ||
        !storageNotice->IsClassSet("error")) {
        std::fprintf(stderr, "[ui-test] Expected storage error banner visible after corrupt load.\n");
        scene.releaseRenderResources();
        return false;
    }
    // Verify clicking the banner padding -> text leaf (active != hover) dismisses #storageNotice on first click.
    const auto noticeBounds = readElementBoundsLogical(desktop, "storageNotice");
    const auto textBounds = readElementBoundsLogical(desktop, "storageNoticeText");
    const float noticePaddingX = noticeBounds.left + 3.0f;
    const float noticePaddingY = noticeBounds.top + 3.0f;
    const float noticeTextX = textBounds.left + textBounds.width * 0.5f;
    const float noticeTextY = noticeBounds.top + noticeBounds.height * 0.5f;
    sendMouseMotion(desktop, noticePaddingX, noticePaddingY);
    const auto* hoveredNoticeBorder = desktop.context()->GetHoverElement();
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, noticePaddingX, noticePaddingY);
    sendMouseMotion(desktop, noticeTextX, noticeTextY);
    const auto* hoveredNoticeText = desktop.context()->GetHoverElement();
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, noticeTextX, noticeTextY);
    if (!hoveredNoticeBorder || !hoveredNoticeText || hoveredNoticeBorder == hoveredNoticeText ||
        storageNotice->IsVisible(true)) {
        std::fprintf(stderr,
                     "[ui-test] Cross-leaf click on storage error banner failed: border=%s(%s) text=%s(%s) "
                     "visible=%d\n",
                     hoveredNoticeBorder ? hoveredNoticeBorder->GetTagName().c_str() : "null",
                     hoveredNoticeBorder ? hoveredNoticeBorder->GetId().c_str() : "",
                     hoveredNoticeText ? hoveredNoticeText->GetTagName().c_str() : "null",
                     hoveredNoticeText ? hoveredNoticeText->GetId().c_str() : "",
                     storageNotice->IsVisible(true) ? 1 : 0);
        scene.releaseRenderResources();
        return false;
    }

    // Starting a new planet (runChanged == true) must NEVER re-display the dismissed storage error.
    configuration.seed = 12U;
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet) ||
        !drawTestFrame(graphics, desktop, scene) || storageNotice->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Dismissed storage error reappeared after new planet creation.\n");
        scene.releaseRenderResources();
        return false;
    }

    // 4. Error banner auto-dismisses at 8 s and #feedback dismisses on click and timeout.
    if (!scene.planet.loadPlanet()) {
        scene.releaseRenderResources();
        return false;
    }
    const auto secondFailedLoad = scene.planet.readWithStorage().operation;
    if (!secondFailedLoad || !waitStorageFinished(scene.planet, secondFailedLoad->number) ||
        !drawTestFrame(graphics, desktop, scene) || !storageNotice->IsVisible(true)) {
        scene.releaseRenderResources();
        return false;
    }
    const std::uint64_t errorBaseNanoseconds = SDL_GetTicksNS();
    if (desktop.pollNotices(errorBaseNanoseconds + 5'000'000'000U) || !storageNotice->IsVisible(true) ||
        !desktop.pollNotices(errorBaseNanoseconds + 9'000'000'000U) || storageNotice->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Storage error banner failed 8 s auto-dismiss check.\n");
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

    // Trigger a real #feedback error via out-of-range target step submit, verify horizontal width >= 300dp & dismisses.
    auto triggerFeedbackError = [&]() {
        replaceFieldText(desktop, "destination", "99");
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

    scene.releaseRenderResources();
    return true;
}

} // namespace derivean::application::test
