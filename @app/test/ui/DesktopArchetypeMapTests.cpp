// Cohesive archetype map panel, smart pins, and Deep Time lock / Sandbox unlock verification test (271 lines).
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include "planet/service/PlanetControl.hpp"
#include <RmlUi/Core/ElementDocument.h>
#include <SDL3/SDL.h>
#include <cstdio>
#include <numbers>
#include <string>

namespace derivean::application::test {
namespace {

using namespace engine::terrainArchetypes;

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

std::string locateUnobstructedArchetypePin(render::device::GraphicsDevice& graphics, ui::DiagnosticHud& desktop,
                                           DesktopScene& scene, const PlanetArchetypePin& fallbackPin) {
    for (int attempt = 0; attempt < 2; ++attempt) {
        const bool panelOpen = desktop.archetypesPanelVisible();
        const ElementBounds panelBounds =
            panelOpen ? readElementBoundsLogical(desktop, "archetypesPanel") : ElementBounds{};
        for (std::size_t pinIndex = 0U; pinIndex < desktop.visibleArchetypePinCount(); ++pinIndex) {
            const std::string candidateIdentifier = "archetypePin_" + std::to_string(pinIndex);
            const auto bounds = readElementBoundsLogical(desktop, candidateIdentifier);
            const float centerX = bounds.left + bounds.width * 0.5f;
            const float centerY = bounds.top + bounds.height * 0.5f;
            const bool overlapsDrawer = panelOpen && centerX >= panelBounds.left - 8.0f &&
                                        centerX <= panelBounds.left + panelBounds.width + 8.0f &&
                                        centerY >= panelBounds.top - 8.0f &&
                                        centerY <= panelBounds.top + panelBounds.height + 8.0f;
            if (!overlapsDrawer && bounds.left > 20.0f && bounds.left + bounds.width < 1240.0f && bounds.top > 48.0f &&
                bounds.top + bounds.height < 640.0f) {
                return candidateIdentifier;
            }
        }
        if (attempt == 1) {
            break;
        }
        constexpr double radiansPerDegree = std::numbers::pi / 180.0;
        auto targetView = scene.planet.view();
        if (targetView.flatMap) {
            targetView.flatCenterLongitudeRadians = fallbackPin.longitudeDegrees * radiansPerDegree;
            targetView.flatCenterLatitudeRadians = fallbackPin.latitudeDegrees * radiansPerDegree;
        } else {
            targetView =
                engine::planetView::setViewSphericalAngles(targetView, -fallbackPin.longitudeDegrees * radiansPerDegree,
                                                           fallbackPin.latitudeDegrees * radiansPerDegree);
        }
        if (!scene.planet.applyView(targetView) || !drawTestFrame(graphics, desktop, scene)) {
            return {};
        }
    }
    return {};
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

    engine::planetRun::Configuration configuration{
        .seed = 42U, .surfaceRefinements = 3U, .stepCount = 4568U, .targetStep = 120U, .mixingAmplitude = 0.05};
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

    // 3. Verify Fallback KPI banner, auto-iterated archetype filter rows, and compact drawer layout.
    auto* fallbackBanner = desktop.document()->GetElementById("archetypeFallbackBanner");
    auto* fallbackSummary = desktop.document()->GetElementById("archetypeFallbackSummary");
    const bool expectsFallbackWarning = catalog.fallbackColumnCount > 0U;
    if (!fallbackBanner || !fallbackSummary || fallbackSummary->GetInnerRML().find("Fallback:") == std::string::npos ||
        fallbackBanner->IsClassSet("archetypeFallbackWarning") != expectsFallbackWarning ||
        fallbackBanner->IsClassSet("archetypeFallbackComplete") == expectsFallbackWarning) {
        return fail("Fallback KPI banner text or warning/complete class mismatch.");
    }
    for (const auto identifier : orderedArchetypeIdentifiers) {
        if (!desktop.document()->GetElementById("archetypeFilter_" +
                                                std::string{archetypeIdentifierStableKey(identifier)})) {
            return fail("Missing auto-iterated archetype filter row in #archetypesPanel.");
        }
    }
    const auto panelBounds = readElementBoundsLogical(desktop, "archetypesPanel");
    const auto filtersBounds = readElementBoundsLogical(desktop, "archetypeCategoryFilters");
    const float trailingBottomGap = (panelBounds.top + panelBounds.height) - (filtersBounds.top + filtersBounds.height);
    if (desktop.document()->GetElementById("archetypeListHeader") != nullptr ||
        desktop.document()->GetElementById("archetypePinList") != nullptr || trailingBottomGap < 6.0f ||
        trailingBottomGap > 16.0f) {
        return fail("#archetypesPanel must omit Smart Pins list and fit compactly around #archetypeCategoryFilters.");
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

    // 5. Click an unobstructed on-map archetype pin -> opens #archetypePopover with telemetry and locked button
    //    during incomplete Deep Time (step 120 / 4568).
    const std::string chosenPinIdentifier = locateUnobstructedArchetypePin(graphics, desktop, scene, catalog.pins[0]);
    if (chosenPinIdentifier.empty() || !clickVisibleElement(desktop, chosenPinIdentifier)) {
        return fail("Failed clicking visible unobstructed archetype pin on 2:1 flat map.");
    }
    auto* popoverBody = desktop.document()->GetElementById("archetypePopoverBody");
    auto* lockedTravelButton =
        popoverBody != nullptr ? popoverBody->QuerySelector("button.archetypeTravelButton") : nullptr;
    if (!desktop.archetypePopoverVisible() ||
        !desktop.document()->GetElementById("archetypePopover")->IsVisible(true) || !popoverBody ||
        !lockedTravelButton || !lockedTravelButton->IsClassSet("inactive") ||
        popoverBody->GetInnerRML().find("4.568 Gyr") == std::string::npos) {
        return fail("Clicking archetype pin during incomplete Deep Time did not show locked #archetypePopover button.");
    }
    if (!clickVisibleElement(desktop, lockedTravelButton->GetId()) || scene.planet.surfaceActive()) {
        return fail("Clicking inactive locked archetype travel button unexpectedly entered 3D surface.");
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

    // 7. Switch to Sandbox (#597) where 3D landing is unlocked immediately, open Archetypes [A], toggle an active
    //    archetype filter OFF/ON, click an on-map pin on the 3D globe -> opens #archetypePopover -> click Land here ->
    //    lands in 3D surface!
    if (!scene.planet.start(makeFastSandboxTestConfiguration(3U, 597U, 4568U)) || !waitPlanetReady(scene.planet) ||
        !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed initializing Sandbox planet for unlocked archetype landing verification.");
    }
    const auto* sandboxFrame = scene.planet.presented();
    if (!sandboxFrame || !sandboxFrame->archetypeCatalog || sandboxFrame->archetypeCatalog->pins.empty()) {
        return fail("Missing PlanetArchetypeCatalog pins on Sandbox planet.");
    }
    const auto& sandboxCatalog = *sandboxFrame->archetypeCatalog;
    sendKeyDown(desktop, SDLK_A, SDL_KMOD_NONE, SDL_SCANCODE_A);
    if (scene.planet.view().flatMap || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed opening #archetypesPanel on Sandbox 3D globe.");
    }
    const std::string primaryPinFilterIdentifier =
        "archetypeFilter_" + std::string{archetypeIdentifierStableKey(sandboxCatalog.pins[0].identifier)};
    if (!clickVisibleElement(desktop, primaryPinFilterIdentifier) ||
        desktop.document()->GetElementById(primaryPinFilterIdentifier)->IsClassSet("chosen") ||
        !clickVisibleElement(desktop, primaryPinFilterIdentifier) ||
        !desktop.document()->GetElementById(primaryPinFilterIdentifier)->IsClassSet("chosen")) {
        return fail("Individual archetype filter toggle failed to turn OFF and back ON.");
    }
    const std::string globePinIdentifier =
        locateUnobstructedArchetypePin(graphics, desktop, scene, sandboxCatalog.pins[0]);
    if (globePinIdentifier.empty() || !clickVisibleElement(desktop, globePinIdentifier) ||
        !desktop.archetypePopoverVisible()) {
        return fail("Clicking on-map archetype pin on 3D globe failed to open #archetypePopover.");
    }
    auto* travelButton =
        desktop.document()->GetElementById("archetypePopoverBody")->QuerySelector("button.archetypeTravelButton");
    if (!travelButton || travelButton->IsClassSet("inactive") ||
        desktop.document()->GetElementById("archetypePopoverBody")->GetInnerRML().find("Land here") ==
            std::string::npos ||
        !clickVisibleElement(desktop, travelButton->GetId()) || !scene.planet.surfaceActive() ||
        scene.planet.surfaceMapOverlayOpen()) {
        return fail("Clicking Land here in #archetypePopover failed to land in 3D surface mode.");
    }

    // 8. Reopen Tab In-Game Map -> Archetypes [A] -> double-click an on-map pin -> teleports straight back to 3D!
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    sendKeyDown(desktop, SDLK_A, SDL_KMOD_NONE, SDL_SCANCODE_A);
    if (!scene.planet.surfaceMapOverlayOpen() || !desktop.archetypesPanelVisible() ||
        !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed reopening Archetypes panel inside Tab In-Game Map.");
    }
    const std::string tabMapPinIdentifier =
        locateUnobstructedArchetypePin(graphics, desktop, scene, sandboxCatalog.pins[0]);
    if (tabMapPinIdentifier.empty() || !clickVisibleElement(desktop, tabMapPinIdentifier) ||
        !clickVisibleElement(desktop, tabMapPinIdentifier) || !scene.planet.surfaceActive() ||
        scene.planet.surfaceMapOverlayOpen()) {
        return fail("Double-clicking on-map archetype pin did not land/teleport directly to 3D surface.");
    }

    std::printf("[archetype-map-ui-test] PASS pins=%zu fallbackColumns=%u/%u\n", sandboxCatalog.pins.size(),
                sandboxCatalog.fallbackColumnCount, sandboxCatalog.totalColumnCount);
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
