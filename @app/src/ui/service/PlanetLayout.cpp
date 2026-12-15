#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include <format>

namespace derivean::application::ui {
void DiagnosticHud::updateLayout() {
    auto& document = *document_;
    const bool home = setupVisible_ && !customSetup_;
    const bool launching = planet_ && planet_->playPending() && !setupVisible_ && !helpVisible_;
    const bool flying = flightVisible_ && !setupVisible_ && !inspectorVisible_ && !helpVisible_;
    const auto viewport = ui::planetViewport(viewportWidthPixels_, viewportHeightPixels_, displayDensityScale_,
                                             inspectorVisible_ || helpVisible_, flightVisible_);
    document.SetClass("home", home);
    const float width = static_cast<float>(viewportWidthPixels_) / displayDensityScale_;
    document.SetClass("narrow", width < 768);
    document.SetClass("compact", viewportHeightPixels_ / displayDensityScale_ < 610);
    document.SetClass("medium", width < 1090);
    auto& stage = element(document, "stage");
    stage.SetProperty("top", std::format("{}px", viewport.y));
    stage.SetProperty("width", std::format("{}px", viewport.w));
    stage.SetProperty("height", std::format("{}px", viewport.h));
    // Keep controls clear of the sampled surface when the planet fills a narrow stage.
    const auto place = [&](const char* identifier, float threshold, const char* before) {
        auto& control = element(document, identifier);
        const bool panel = (inspectorVisible() || helpVisible_) && viewport.w < threshold * displayDensityScale_;
        auto& owner = panel ? element(document, "inspection") : stage;
        if (control.GetParentNode() != &owner) {
            auto& next = element(document, panel ? before : "feedback");
            owner.InsertBefore(control.GetParentNode()->RemoveChild(&control), &next);
        }
    };
    place("navigation", 480, "surfaceControls");
    place("legend", 840, "depthControls");
    auto& load = element(document, "loadPlanet");
    auto& loadOwner = element(document, home ? "choices" : "actions");
    if (load.GetParentNode() != &loadOwner) {
        auto& next = element(document, home ? "playError" : "help");
        loadOwner.InsertBefore(load.GetParentNode()->RemoveChild(&load), &next);
    }
    load.SetClass("quiet", !home);
    label(document, "loadPlanet", home ? "Load" : "Load planet");
    auto& notice = element(document, "storageNotice");
    auto& noticeOwner = flying || launching ? stage : element(document, "header");
    if (notice.GetParentNode() != &noticeOwner) {
        auto& next = element(document, flying || launching ? "feedback" : "actions");
        noticeOwner.InsertBefore(notice.GetParentNode()->RemoveChild(&notice), &next);
    }
    show(document, "launch", launching);
    show(document, "launchTip", launching);
    show(document, "header", !flying && !launching);
    show(document, "home", home);
    show(document, "form", customSetup_);
    show(document, "actions", interactive_);
    show(document, "setup", setupVisible_);
    show(document, "guide", helpVisible_);
    show(document, "shade", helpVisible_);
    show(document, "newPlanet", !setupVisible_);
    show(document, "savePlanet", !setupVisible_ && displayedRun_);
    show(document, "identity", !setupVisible_ && displayedRun_);
    show(document, "stage", !setupVisible_);
    show(document, "waiting", !globeAvailable_ && !launching);
    show(document, "navigation", !flying && globeAvailable_ && interactive_);
    show(document, "localTerrainStatus", !flying && localTerrainVisible_);
    show(document, "timeline", !flying && !launching && !setupVisible_ && displayedRun_);
    show(document, "transport", interactive_);
    show(document, "details", !launching && inspectorVisible() && !setupVisible_);
    show(document, "setupSystem", inspectorVisible() && !displayedRun_);
    element(document, "guide").SetClass("setupDetails", setupVisible_);
    show(document, "inspection", globeAvailable_);
    show(document, "inspect", !setupVisible_ || !displayedRun_);
    element(document, "details").SetClass("setupDetails", !displayedRun_);
    element(document, "inspect").SetClass("chosen", inspectorVisible());
    element(document, "help").SetClass("chosen", helpVisible_);
    label(document, "inspect", globeAvailable_ ? "Inspector   [I]" : "System   [I]");
    if (!globeAvailable_) {
        show(document, "crosshair", false);
        show(document, "flyHere", false);
        show(document, "legend", false);
        show(document, "mapOverlay", false);
    }
}

void DiagnosticHud::showInspector(bool visible) {
    inspectorVisible_ = visible;
    if (planet_) {
        planet_->showInspector(visible);
    }
    showHelp(false);
}

void DiagnosticHud::showSetup(bool visible) {
    if (!visible) {
        customSetup_ = false;
    } else if (planet_) {
        customSetup_ = true;
        openForm(*document_, planet_->read().configuration, displayedRun_ != 0);
    }
    setupVisible_ = visible;
    showHelp(false);
}

void DiagnosticHud::showHelp(bool visible) {
    dragOrigin_.reset();
    document_->Focus();
    helpVisible_ = visible;
    // A guide or inspector change may precede the next map transition or pan in this input batch.
    if (planet_ && !setupVisible_) {
        planet_->resizeViewport(widthPixels(), heightPixels(), displayDensityScale(), helpVisible_);
        if (!visible && planet_->localTerrainActive()) {
            planet_->pumpLocalTerrain();
        }
    }
    updateLayout();
    // Closing a panel can reuse a paused frame without another updatePlanet.
    updateFeedback();
}

} // namespace derivean::application::ui
