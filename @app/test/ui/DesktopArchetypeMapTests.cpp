#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include <SDL3/SDL.h>
#include <cstdio>
#include <string>

namespace derivean::application::test {
namespace {

bool clickVisibleElement(ui::DiagnosticHud& desktop, const std::string& identifier) {
    auto* elementPointer = desktop.document()->GetElementById(identifier);
    if (!elementPointer || !elementPointer->IsVisible(true)) {
        return false;
    }
    const auto bounds = readElementBoundsLogical(desktop, identifier);
    const float centerX = bounds.left + bounds.width * 0.5f;
    const float centerY = bounds.top + bounds.height * 0.5f;
    sendMouseMotion(desktop, centerX, centerY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, centerX, centerY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, centerX, centerY);
    return true;
}

bool runArchetypeMapPanelVerification(render::device::GraphicsDevice& graphics) {
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphics, 1280, 720, 1.0f, false, false)) {
        return false;
    }
    DesktopScene scene;
    desktop.bindPlanet(scene.planet);

    auto fail = [&](const char* message) {
        std::fprintf(stderr, "[archetype-map-ui-test] %s\n", message);
        scene.releaseRenderResources();
        return false;
    };

    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 3U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 120U;
    configuration.mixingAmplitude = 0.05;
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet) ||
        !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to initialize and evolve test planet for archetype map UI.");
    }

    const auto* preparedFrame = scene.planet.presented();
    if (!preparedFrame || !preparedFrame->archetypeCatalog || preparedFrame->archetypeCatalog->totalColumnCount == 0U ||
        preparedFrame->archetypeCatalog->pins.empty()) {
        return fail("Expected off-main-thread PlanetArchetypeCatalog with populated pins on PlanetFrame.");
    }
    const auto& catalog = *preparedFrame->archetypeCatalog;

    // 1. Default clean map: Archetypes panel and smart pins start OFF, button visible in #navigation, Atlas says [N].
    auto* archetypesButton = desktop.document()->GetElementById("toggleArchetypesPanel");
    auto* atlasButton = desktop.document()->GetElementById("toggleAtlasLabels");
    if (!archetypesButton || !archetypesButton->IsVisible(true) || desktop.archetypesPanelVisible() ||
        desktop.archetypePinsVisible() || desktop.visibleArchetypePinCount() != 0U || !atlasButton ||
        atlasButton->GetInnerRML() != "Atlas [N]") {
        return fail("Default Archetypes button/pin state or Atlas [N] label contract violated.");
    }

    // 2. Switch to 2:1 flat map, open Legend [L], then press A -> Archetypes panel opens and closes Legend mutually.
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    if (!scene.planet.view().flatMap || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to switch to 2:1 flat map.");
    }
    sendKeyDown(desktop, SDLK_L, SDL_KMOD_NONE, SDL_SCANCODE_L);
    if (!desktop.legendPanelVisible()) {
        return fail("L failed to open Legend panel before mutual exclusion check.");
    }
    sendKeyDown(desktop, SDLK_A, SDL_KMOD_NONE, SDL_SCANCODE_A);
    if (!desktop.archetypesPanelVisible() || desktop.legendPanelVisible() || desktop.mapLayersPanelVisible() ||
        !desktop.document()->GetElementById("archetypesPanel")->IsVisible(true) || !desktop.archetypePinsVisible() ||
        desktop.visibleArchetypePinCount() == 0U) {
        return fail("A failed to open #archetypesPanel mutually exclusively with active smart pins.");
    }

    // 3. Verify Fallback KPI banner and auto-iterated archetype filter rows for every orderedArchetypeIdentifiers
    // entry.
    auto* fallbackBanner = desktop.document()->GetElementById("archetypeFallbackBanner");
    auto* fallbackSummary = desktop.document()->GetElementById("archetypeFallbackSummary");
    const bool expectsFallbackWarning = catalog.fallbackColumnCount > 0U;
    if (!fallbackBanner || !fallbackSummary || fallbackSummary->GetInnerRML().find("Fallback:") == std::string::npos ||
        fallbackBanner->IsClassSet("archetypeFallbackWarning") != expectsFallbackWarning ||
        fallbackBanner->IsClassSet("archetypeFallbackComplete") == expectsFallbackWarning) {
        return fail("Fallback KPI banner text or warning/complete class mismatch.");
    }
    for (const auto identifier : engine::terrainArchetypes::orderedArchetypeIdentifiers) {
        const std::string filterIdentifier =
            std::string{"archetypeFilter_"} +
            std::string{engine::terrainArchetypes::archetypeIdentifierStableKey(identifier)};
        if (!desktop.document()->GetElementById(filterIdentifier)) {
            return fail("Missing auto-iterated archetype filter row in #archetypesPanel.");
        }
    }

    // 4. Verify None / All / Pins On-Off quick chips and persistent pins after panel close.
    if (!clickVisibleElement(desktop, "archetypeFilterNone") || desktop.visibleArchetypePinCount() != 0U) {
        return fail("None chip did not hide all archetype smart pins.");
    }
    if (!clickVisibleElement(desktop, "archetypeFilterAll") || desktop.visibleArchetypePinCount() == 0U) {
        return fail("All chip did not restore archetype smart pins.");
    }
    if (!clickVisibleElement(desktop, "toggleArchetypePins") || desktop.archetypePinsVisible() ||
        desktop.visibleArchetypePinCount() != 0U) {
        return fail("Pins On chip did not toggle archetype pins OFF.");
    }
    if (!clickVisibleElement(desktop, "toggleArchetypePins") || !desktop.archetypePinsVisible() ||
        desktop.visibleArchetypePinCount() == 0U) {
        return fail("Pins Off chip did not toggle archetype pins back ON persistently.");
    }

    // 5. Click an unobstructed on-map archetype pin -> opens #archetypePopover with telemetry and Land here button.
    std::string chosenPinIdentifier;
    for (std::size_t pinIndex = 0U; pinIndex < desktop.visibleArchetypePinCount(); ++pinIndex) {
        const std::string candidateIdentifier = "archetypePin_" + std::to_string(pinIndex);
        const auto bounds = readElementBoundsLogical(desktop, candidateIdentifier);
        if (bounds.left > 310.0f && bounds.left + bounds.width < 1240.0f && bounds.top > 48.0f &&
            bounds.top + bounds.height < 640.0f) {
            chosenPinIdentifier = candidateIdentifier;
            break;
        }
    }
    if (chosenPinIdentifier.empty()) {
        // Fall back to focusing pin 0 via list row so it centers in the viewport.
        if (!clickVisibleElement(desktop, "archetypeListFocus_0")) {
            return fail("Could not locate an unobstructed archetype pin or focus list row 0.");
        }
    } else if (!clickVisibleElement(desktop, chosenPinIdentifier)) {
        return fail("Failed clicking visible archetype pin on 2:1 flat map.");
    }
    auto* popoverBody = desktop.document()->GetElementById("archetypePopoverBody");
    if (!desktop.archetypePopoverVisible() ||
        !desktop.document()->GetElementById("archetypePopover")->IsVisible(true) || !popoverBody ||
        popoverBody->GetInnerRML().find("Land here") == std::string::npos) {
        return fail("Clicking archetype pin did not open #archetypePopover with Land here button.");
    }

    // 6. Esc closes #archetypePopover first, then #archetypesPanel, without opening Home Menu.
    sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);
    if (desktop.archetypePopoverVisible() || !desktop.archetypesPanelVisible() || desktop.homeMenuVisible()) {
        return fail("First Esc should close #archetypePopover while keeping #archetypesPanel open.");
    }
    sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);
    if (desktop.archetypesPanelVisible() || desktop.homeMenuVisible()) {
        return fail("Second Esc should close #archetypesPanel without opening Home Menu.");
    }
    if (!desktop.archetypePinsVisible() || desktop.visibleArchetypePinCount() == 0U) {
        return fail("Pinned archetype smart pins should stay visible after closing #archetypesPanel.");
    }

    // 7. Switch to 3D Globe, reopen Archetypes [A], toggle an active archetype filter OFF/ON, focus list row 0,
    //    and click Land here -> lands in 3D surface!
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    sendKeyDown(desktop, SDLK_A, SDL_KMOD_NONE, SDL_SCANCODE_A);
    if (scene.planet.view().flatMap || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed switching to 3D globe with #archetypesPanel open.");
    }
    const std::string primaryPinFilterIdentifier =
        std::string{"archetypeFilter_"} +
        std::string{engine::terrainArchetypes::archetypeIdentifierStableKey(catalog.pins[0].identifier)};
    if (!clickVisibleElement(desktop, primaryPinFilterIdentifier) ||
        desktop.document()->GetElementById(primaryPinFilterIdentifier)->IsClassSet("chosen") ||
        !clickVisibleElement(desktop, primaryPinFilterIdentifier) ||
        !desktop.document()->GetElementById(primaryPinFilterIdentifier)->IsClassSet("chosen")) {
        return fail("Individual archetype filter toggle failed to turn OFF and back ON.");
    }
    if (!clickVisibleElement(desktop, "archetypeListFocus_0") || !desktop.archetypePopoverVisible()) {
        return fail("Focusing archetype list row 0 on 3D globe failed to open #archetypePopover.");
    }
    if (!clickVisibleElement(desktop, "archetypeTravel_0") || !scene.planet.surfaceActive() ||
        scene.planet.surfaceMapOverlayOpen()) {
        return fail("Clicking Land here (#archetypeTravel_0) failed to land in 3D surface mode.");
    }

    // 8. Reopen Tab In-Game Map -> Archetypes [A] -> double-click list row 0 -> teleports straight back to 3D!
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    sendKeyDown(desktop, SDLK_A, SDL_KMOD_NONE, SDL_SCANCODE_A);
    if (!scene.planet.surfaceMapOverlayOpen() || !desktop.archetypesPanelVisible() ||
        !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed reopening Archetypes panel inside Tab In-Game Map.");
    }
    if (!clickVisibleElement(desktop, "archetypeListFocus_0") ||
        !clickVisibleElement(desktop, "archetypeListFocus_0") || !scene.planet.surfaceActive() ||
        scene.planet.surfaceMapOverlayOpen()) {
        return fail("Double-clicking #archetypeListFocus_0 did not land/teleport directly to 3D surface.");
    }

    std::printf("[archetype-map-ui-test] PASS pins=%zu fallbackColumns=%u/%u\n", catalog.pins.size(),
                catalog.fallbackColumnCount, catalog.totalColumnCount);
    scene.releaseRenderResources();
    return true;
}

} // namespace

bool verifyArchetypeMapPanelAndSmartPins(render::device::GraphicsDevice& graphicsDevice) {
    if (SDL_Window* hiddenWindow = SDL_CreateWindow("DeRivean Archetype Map Test", 1280, 720, SDL_WINDOW_HIDDEN)) {
        render::device::GraphicsDevice desktopGraphics;
        bool passed = false;
        if (desktopGraphics.initialize(hiddenWindow)) {
            passed = runArchetypeMapPanelVerification(desktopGraphics);
            desktopGraphics.shutdown();
        }
        SDL_DestroyWindow(hiddenWindow);
        return passed;
    }
    return runArchetypeMapPanelVerification(graphicsDevice);
}

} // namespace derivean::application::test
