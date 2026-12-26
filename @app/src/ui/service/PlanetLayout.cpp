#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <format>

namespace derivean::application::ui {

void DiagnosticHud::updateLayout() {
    auto& document = *document_;
    const auto& visibility = panelVisibility_;
    const bool home = visibility.setupVisible && !visibility.customSetup;
    const bool inThreeDimensionalSurface = visibility.surfaceModeActive && !visibility.surfaceMapOverlayOpen;
    const bool hideChromeForSurface = inThreeDimensionalSurface && !visibility.setupVisible;
    const auto viewport =
        ui::planetViewport(viewportWidthPixels_, viewportHeightPixels_, displayDensityScale_,
                           visibility.inspectorVisible || visibility.helpVisible, hideChromeForSurface);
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
    place("navigation", 260.0f, "surfaceControls");
    place("legend", 840.0f, "depthControls");

    auto& storageNotice = element(document, "storageNotice");
    auto& storageNoticeOwner = visibility.setupVisible ? element(document, "setup")
                                                       : (hideChromeForSurface ? stage : element(document, "header"));
    if (storageNotice.GetParentNode() != &storageNoticeOwner) {
        auto& next =
            element(document, visibility.setupVisible ? "home" : (hideChromeForSurface ? "feedback" : "actions"));
        storageNoticeOwner.InsertBefore(storageNotice.GetParentNode()->RemoveChild(&storageNotice), &next);
    }

    auto& load = element(document, "loadPlanet");
    auto& loadOwner = element(document, home ? "choices" : "actions");
    if (load.GetParentNode() != &loadOwner) {
        auto& next = element(document, home ? "homeDivider" : "inspect");
        loadOwner.InsertBefore(load.GetParentNode()->RemoveChild(&load), &next);
    }
    load.SetClass("quiet", !home);
    label(document, "loadPlanet", "Load");

    const bool showHeaderBar = !hideChromeForSurface && !visibility.setupVisible;
    show(document, "header", showHeaderBar);
    show(document, "home", home);
    show(document, "form", visibility.customSetup);
    show(document, "actions", visibility.interactive && showHeaderBar);
    show(document, "setup", visibility.setupVisible);
    show(document, "pauseMenu", visibility.homeMenuVisible && !visibility.setupVisible && !visibility.helpVisible);
    show(document, "guide", visibility.helpVisible);
    show(document, "shade", visibility.helpVisible || (visibility.homeMenuVisible && !visibility.setupVisible));
    show(document, "newPlanet", showHeaderBar);
    show(document, "savePlanet", showHeaderBar && visibility.displayedRun != 0U);
    show(document, "openMenu", showHeaderBar && visibility.displayedRun != 0U);
    show(document, "identity", showHeaderBar && visibility.displayedRun != 0U);
    show(document, "stage", !visibility.setupVisible);
    show(document, "waiting", !visibility.globeAvailable);
    show(document, "zoomOut", !inThreeDimensionalSurface);
    show(document, "zoomIn", !inThreeDimensionalSurface);
    show(document, "resetView", !inThreeDimensionalSurface);
    show(document, "toggleProjection", !inThreeDimensionalSurface);
    show(document, "toggleContours", !inThreeDimensionalSurface);
    show(document, "toggleLegendPanel", !inThreeDimensionalSurface);
    show(document, "toggleMapLayersPanel", !inThreeDimensionalSurface);
    show(document, "crosshair",
         inThreeDimensionalSurface && visibility.globeAvailable && !visibility.setupVisible &&
             !visibility.helpVisible && !visibility.homeMenuVisible);
    show(document, "localTerrainStatus",
         inThreeDimensionalSurface && visibility.globeAvailable && !visibility.setupVisible);
    const bool showNavigation = visibility.globeAvailable && visibility.interactive && !hideChromeForSurface;
    const bool navigationInsideStage = showNavigation && element(document, "navigation").GetParentNode() == &stage;
    const float stageLogicalWidth = static_cast<float>(viewport.w) / displayDensityScale_;
    const bool showPlanetaryClock = visibility.globeAvailable && !visibility.setupVisible;
    show(document, "planetaryClockBar", showPlanetaryClock);
    element(document, "planetaryClockBar")
        .SetClass("belowNavigation", navigationInsideStage && stageLogicalWidth < 1120.0f);
    if (!showPlanetaryClock) {
        label(document, "planetaryClockPill", "");
    }
    if (!inThreeDimensionalSurface || !visibility.globeAvailable || visibility.setupVisible) {
        show(document, "bolideCountdownPill", false);
        label(document, "bolideCountdownPill", "");
    }
    show(document, "navigation", showNavigation);
    show(document, "timeline", !visibility.setupVisible && visibility.displayedRun != 0U && !hideChromeForSurface);
    show(document, "transport", visibility.interactive);
    show(document, "details", inspectorVisible() && !visibility.setupVisible);
    element(document, "guide").SetClass("setupDetails", visibility.setupVisible);
    element(document, "guide").SetClass("fullHeight", hideChromeForSurface);
    show(document, "inspection", visibility.globeAvailable);
    show(document, "inspect", showHeaderBar && visibility.globeAvailable);
    element(document, "details").SetClass("setupDetails", visibility.displayedRun == 0U);
    element(document, "details").SetClass("fullHeight", hideChromeForSurface);
    element(document, "inspect").SetClass("chosen", inspectorVisible());
    element(document, "openMenu").SetClass("chosen", visibility.homeMenuVisible);
    element(document, "help").SetClass("chosen", visibility.helpVisible);
    if (!visibility.globeAvailable || inThreeDimensionalSurface) {
        show(document, "legend", false);
    }
    refreshMapOverlays();
    if (!inThreeDimensionalSurface || visibility.setupVisible || visibility.helpVisible || visibility.homeMenuVisible ||
        inspectorVisible()) {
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
        panelVisibility_.helpVisible = false;
        panelVisibility_.homeMenuVisible = false;
    }
    updateLayout();
}

void DiagnosticHud::showSetup(bool visible) {
    panelVisibility_.setupVisible = visible;
    panelVisibility_.customSetup = visible && panelVisibility_.displayedRun != 0U;
    if (visible) {
        panelVisibility_.helpVisible = false;
        panelVisibility_.homeMenuVisible = false;
        if (planet_) {
            openForm(*document_, planet_->read().configuration, panelVisibility_.displayedRun != 0U);
            updateStorageButtons();
        }
    }
    label(*document_, "playError", "");
    cancelPointerInteractions(true);
    updateLayout();
}

void DiagnosticHud::showHomeMenu(bool visible) {
    panelVisibility_.homeMenuVisible = visible;
    if (visible) {
        panelVisibility_.helpVisible = false;
        if (planet_) {
            updateStorageButtons();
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
