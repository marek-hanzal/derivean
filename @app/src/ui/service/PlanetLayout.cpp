#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Context.h>
#include <format>

namespace derivean::application::ui {

void DiagnosticHud::updateLayout() {
    auto& document = *document_;
    surfaceStatusCache_.hasCachedBolideVisible = false;
    surfaceStatusCache_.hasCachedClockBarVisible = false;
    surfaceStatusCache_.hasCachedLegendVisible = false;
    surfaceStatusCache_.hasCachedTerrainStatusText = false;
    surfaceStatusCache_.hasCachedTerrainStatusDiscreteKey = false;
    surfaceStatusCache_.lastTerrainStatusRefreshNanoseconds = 0U;
    surfaceStatusCache_.lastBolideStatusRefreshNanoseconds = 0U;
    surfaceStatusCache_.hasCachedBolideSummaryText = false;
    surfaceStatusCache_.hasCachedClockPillText = false;
    const auto& visibility = panelVisibility_;
    const bool home = visibility.setupVisible && !visibility.customSetup;
    const bool inThreeDimensionalSurface = visibility.surfaceModeActive && !visibility.surfaceMapOverlayOpen;
    const bool hideChromeForSurface = inThreeDimensionalSurface && !visibility.setupVisible;
    const auto viewport = computePlanetViewport(
        viewportWidthPixels_, viewportHeightPixels_, displayDensityScale_,
        (!inThreeDimensionalSurface && visibility.inspectorVisible) || visibility.helpVisible, hideChromeForSurface);
    document.SetClass("home", home);
    const float width = static_cast<float>(viewportWidthPixels_) / displayDensityScale_;
    document.SetClass("narrow", width < 768.0f);
    document.SetClass("compact", static_cast<float>(viewportHeightPixels_) / displayDensityScale_ < 610.0f);
    document.SetClass("medium", width < 1090.0f);

    auto& stage = element(document, "stage");
    stage.SetProperty("top", std::format("{}px", viewport.y));
    stage.SetProperty("width", std::format("{}px", viewport.w));
    stage.SetProperty("height", std::format("{}px", viewport.h));

    const auto place = [&](const char* identifier, float threshold, const char* before) {
        auto& control = element(document, identifier);
        const bool panel =
            (inspectorVisible() || visibility.helpVisible) && viewport.w < threshold * displayDensityScale_;
        auto& owner = panel ? element(document, "inspection") : stage;
        if (control.GetParentNode() != &owner) {
            auto& next = element(document, panel ? before : "feedback");
            owner.InsertBefore(control.GetParentNode()->RemoveChild(&control), &next);
        }
    };
    place("navigation", 260.0f, "vectorControls");
    place("legend", 780.0f, "readings");

    auto& storageNotice = element(document, "storageNotice");
    auto& storageNoticeOwner = visibility.setupVisible ? element(document, "setup") : stage;
    if (storageNotice.GetParentNode() != &storageNoticeOwner) {
        auto& next = element(document, visibility.setupVisible ? "home" : "feedback");
        storageNoticeOwner.InsertBefore(storageNotice.GetParentNode()->RemoveChild(&storageNotice), &next);
    }

    show(document, "home", home);
    show(document, "form", visibility.customSetup);
    show(document, "setup", visibility.setupVisible);
    show(document, "pauseMenu",
         visibility.homeMenuVisible && !visibility.setupVisible && !visibility.helpVisible && !archiveBrowser_.visible);
    show(document, "archiveBrowser", archiveBrowser_.visible && !visibility.helpVisible);
    show(document, "guide", visibility.helpVisible);
    show(document, "shade",
         visibility.helpVisible || archiveBrowser_.visible || (visibility.homeMenuVisible && !visibility.setupVisible));
    show(document, "stage", !visibility.setupVisible);
    show(document, "waiting", !visibility.globeAvailable);
    show(document, "toggleContours", !inThreeDimensionalSurface);
    show(document, "toggleLegendPanel", !inThreeDimensionalSurface);
    show(document, "toggleMapLayersPanel", !inThreeDimensionalSurface);
    show(document, "toggleArchetypesPanel", !inThreeDimensionalSurface);
    show(document, "crosshair",
         inThreeDimensionalSurface && visibility.globeAvailable && !visibility.setupVisible &&
             !visibility.helpVisible && !visibility.homeMenuVisible && !archiveBrowser_.visible &&
             !visibility.surfaceInspectorVisible);
    show(document, "localTerrainStatus",
         inThreeDimensionalSurface && visibility.globeAvailable && !visibility.setupVisible);
    const bool showNavigation = visibility.globeAvailable && visibility.interactive && !hideChromeForSurface;
    const bool showPlanetaryClock = inThreeDimensionalSurface && visibility.globeAvailable && !visibility.setupVisible;
    show(document, "planetaryClockBar", showPlanetaryClock);
    show(document, "surfaceTimeScaleControls", showPlanetaryClock);
    const float stageWidthLogical = static_cast<float>(viewport.w) / displayDensityScale_;
    show(document, "performanceOverlay", visibility.performanceOverlayVisible);
    element(document, "performanceOverlay")
        .SetClass("belowTopChrome", showNavigation || (showPlanetaryClock && stageWidthLogical < 1080.0f));
    if (!visibility.globeAvailable || !inThreeDimensionalSurface) {
        label(document, "planetaryClockPill", "");
    }
    if (!inThreeDimensionalSurface || !visibility.globeAvailable || visibility.setupVisible) {
        show(document, "bolideCountdownPill", false);
        label(document, "bolideCountdownPill", "");
    }
    show(document, "navigation", showNavigation);
    show(document, "surfaceLandingControls", showNavigation);
    element(document, "surfaceLandingControls")
        .SetClass("stackedBelowNavigation", viewport.w < static_cast<int>(540.0f * displayDensityScale_));
    show(document, "shortcutStrip", showNavigation);
    show(document, "timeline", !visibility.setupVisible && visibility.displayedRun != 0U && !hideChromeForSurface);
    show(document, "transport", visibility.interactive);
    show(document, "details", inspectorVisible() && !visibility.setupVisible && !inThreeDimensionalSurface);
    if (!inThreeDimensionalSurface || visibility.setupVisible || !visibility.surfaceInspectorVisible) {
        show(document, "surfaceInspectorOverlay", false);
        show(document, "surfaceInspectionPinLayer", false);
        surfaceInspectorOverlayCache_.lastOverlayVisible = false;
        surfaceInspectorOverlayCache_.lastPinVisible = false;
    }
    element(document, "guide").SetClass("setupDetails", visibility.setupVisible);
    element(document, "guide").SetClass("fullHeight", hideChromeForSurface);
    show(document, "inspection", visibility.globeAvailable);
    element(document, "details").SetClass("setupDetails", visibility.displayedRun == 0U);
    element(document, "details").SetClass("fullHeight", hideChromeForSurface);
    element(document, "help").SetClass("chosen", visibility.helpVisible);
    if (!visibility.globeAvailable || inThreeDimensionalSurface) {
        show(document, "legend", false);
    }
    refreshMapOverlays(false);
    if (!inThreeDimensionalSurface || visibility.setupVisible || visibility.helpVisible || visibility.homeMenuVisible ||
        archiveBrowser_.visible || visibility.surfaceInspectorVisible ||
        (!inThreeDimensionalSurface && inspectorVisible())) {
        releaseSurfacePointerLock();
    } else if (visibility.globeAvailable) {
        acquireSurfacePointerLock();
    }
    if (context_ != nullptr) {
        context_->Update();
    }
}

void DiagnosticHud::showInspector(bool visible) {
    panelVisibility_.inspectorVisible = visible;
    if (planet_) {
        planet_->showInspector(visible);
    }
    if (visible) {
        archiveBrowser_.visible = false;
        panelVisibility_.helpVisible = false;
        panelVisibility_.homeMenuVisible = false;
    }
    updateLayout();
}

void DiagnosticHud::showSetup(bool visible) {
    panelVisibility_.setupVisible = visible;
    panelVisibility_.customSetup = visible && panelVisibility_.displayedRun != 0U;
    if (visible) {
        archiveBrowser_.visible = false;
        panelVisibility_.helpVisible = false;
        panelVisibility_.homeMenuVisible = false;
        if (planet_) {
            openForm(*document_, planet_->read().configuration, panelVisibility_.displayedRun != 0U);
            updateStorageButtons(false);
        }
    }
    label(*document_, "playError", "");
    cancelPointerInteractions(true);
    updateLayout();
}

void DiagnosticHud::showHomeMenu(bool visible) {
    panelVisibility_.homeMenuVisible = visible;
    if (visible) {
        archiveBrowser_.visible = false;
        panelVisibility_.helpVisible = false;
        if (planet_) {
            updateStorageButtons(false);
        }
    }
    cancelPointerInteractions(true);
    updateLayout();
}

void DiagnosticHud::showHelp(bool visible) {
    panelVisibility_.helpVisible = visible;
    cancelPointerInteractions(true);
    updateLayout();
}

} // namespace derivean::application::ui
