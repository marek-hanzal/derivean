#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <format>

namespace derivean::application::ui {

void DiagnosticHud::updateLayout() {
    auto& document = *document_;
    const bool home = setupVisible_ && !customSetup_;
    const bool inThreeDimensionalSurface = surfaceModeActive_ && !surfaceMapOverlayOpen_;
    const bool hideChromeForSurface = inThreeDimensionalSurface && !setupVisible_;
    const auto viewport = ui::planetViewport(viewportWidthPixels_, viewportHeightPixels_, displayDensityScale_,
                                             inspectorVisible_ || helpVisible_, hideChromeForSurface);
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
        const bool panel = (inspectorVisible() || helpVisible_) && viewport.w < threshold * displayDensityScale_;
        auto& owner = panel ? element(document, "inspection") : stage;
        if (control.GetParentNode() != &owner) {
            auto& next = element(document, panel ? before : "feedback");
            owner.InsertBefore(control.GetParentNode()->RemoveChild(&control), &next);
        }
    };
    place("navigation", 260.0f, "surfaceControls");
    place("legend", 840.0f, "depthControls");

    auto& storageNotice = element(document, "storageNotice");
    auto& storageNoticeOwner =
        setupVisible_ ? element(document, "setup") : (hideChromeForSurface ? stage : element(document, "header"));
    if (storageNotice.GetParentNode() != &storageNoticeOwner) {
        auto& next = element(document, setupVisible_ ? "home" : (hideChromeForSurface ? "feedback" : "actions"));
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

    const bool showHeaderBar = !hideChromeForSurface && !setupVisible_;
    show(document, "header", showHeaderBar);
    show(document, "home", home);
    show(document, "form", customSetup_);
    show(document, "actions", interactive_ && showHeaderBar);
    show(document, "setup", setupVisible_);
    show(document, "pauseMenu", homeMenuVisible_ && !setupVisible_ && !helpVisible_);
    show(document, "guide", helpVisible_);
    show(document, "shade", helpVisible_ || (homeMenuVisible_ && !setupVisible_));
    show(document, "newPlanet", showHeaderBar);
    show(document, "savePlanet", showHeaderBar && displayedRun_ != 0U);
    show(document, "openMenu", showHeaderBar && displayedRun_ != 0U);
    show(document, "identity", showHeaderBar && displayedRun_ != 0U);
    show(document, "stage", !setupVisible_);
    show(document, "waiting", !globeAvailable_);
    show(document, "zoomOut", !inThreeDimensionalSurface);
    show(document, "zoomIn", !inThreeDimensionalSurface);
    show(document, "resetView", !inThreeDimensionalSurface);
    show(document, "toggleProjection", !inThreeDimensionalSurface);
    show(document, "toggleLegendPanel", !inThreeDimensionalSurface);
    show(document, "toggleMapLayersPanel", !inThreeDimensionalSurface);
    show(document, "crosshair",
         inThreeDimensionalSurface && globeAvailable_ && !setupVisible_ && !helpVisible_ && !homeMenuVisible_);
    show(document, "localTerrainStatus", inThreeDimensionalSurface && globeAvailable_ && !setupVisible_);
    if (!inThreeDimensionalSurface || !globeAvailable_ || setupVisible_) {
        show(document, "bolideCountdownPill", false);
        label(document, "bolideCountdownPill", "");
    }
    show(document, "navigation", globeAvailable_ && interactive_ && !hideChromeForSurface);
    show(document, "timeline", !setupVisible_ && displayedRun_ != 0U && !hideChromeForSurface);
    show(document, "transport", interactive_);
    show(document, "details", inspectorVisible() && !setupVisible_);
    element(document, "guide").SetClass("setupDetails", setupVisible_);
    element(document, "guide").SetClass("fullHeight", hideChromeForSurface);
    show(document, "inspection", globeAvailable_);
    show(document, "inspect", showHeaderBar && globeAvailable_);
    element(document, "details").SetClass("setupDetails", displayedRun_ == 0U);
    element(document, "details").SetClass("fullHeight", hideChromeForSurface);
    element(document, "inspect").SetClass("chosen", inspectorVisible());
    element(document, "openMenu").SetClass("chosen", homeMenuVisible_);
    element(document, "help").SetClass("chosen", helpVisible_);
    if (!globeAvailable_ || inThreeDimensionalSurface) {
        show(document, "legend", false);
    }
    refreshMapOverlays();
    if (!inThreeDimensionalSurface || setupVisible_ || helpVisible_ || homeMenuVisible_ || inspectorVisible()) {
        releaseSurfacePointerLock();
    } else if (globeAvailable_) {
        acquireSurfacePointerLock();
    }
    if (context_ != nullptr) {
        context_->Update();
    }
}

void DiagnosticHud::showInspector(bool visible) {
    inspectorVisible_ = visible;
    if (planet_) {
        planet_->showInspector(visible);
    }
    if (visible) {
        helpVisible_ = false;
        homeMenuVisible_ = false;
    }
    updateLayout();
}

void DiagnosticHud::showSetup(bool visible) {
    setupVisible_ = visible;
    customSetup_ = visible && displayedRun_ != 0U;
    if (visible) {
        helpVisible_ = false;
        homeMenuVisible_ = false;
        if (planet_) {
            planet_->refreshSavedPlanetAvailability();
            openForm(*document_, planet_->read().configuration, displayedRun_ != 0U);
            const auto operation = planet_->readWithStorage().operation;
            updateStorageButtons(operation && operation->phase == engine::planetStorage::OperationPhase::pending);
        }
    }
    label(*document_, "playError", "");
    cancelPointerInteractions(true);
    updateLayout();
}

void DiagnosticHud::showHomeMenu(bool visible) {
    homeMenuVisible_ = visible;
    if (visible) {
        helpVisible_ = false;
        if (planet_) {
            planet_->refreshSavedPlanetAvailability();
            const auto operation = planet_->readWithStorage().operation;
            updateStorageButtons(operation && operation->phase == engine::planetStorage::OperationPhase::pending);
        }
    }
    cancelPointerInteractions(true);
    updateLayout();
}

void DiagnosticHud::showHelp(bool visible) {
    helpVisible_ = visible;
    cancelPointerInteractions(true);
    updateLayout();
}

} // namespace derivean::application::ui
