#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <format>

namespace derivean::application::ui {

void DiagnosticHud::updateLayout() {
    auto& document = *document_;
    const bool home = setupVisible_ && !customSetup_;
    const auto viewport = ui::planetViewport(viewportWidthPixels_, viewportHeightPixels_, displayDensityScale_,
                                             inspectorVisible_ || helpVisible_, false);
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
    place("navigation", 480.0f, "surfaceControls");
    place("legend", 840.0f, "depthControls");

    auto& load = element(document, "loadPlanet");
    auto& loadOwner = element(document, home ? "choices" : "actions");
    if (load.GetParentNode() != &loadOwner) {
        auto& next = element(document, home ? "playError" : "help");
        loadOwner.InsertBefore(load.GetParentNode()->RemoveChild(&load), &next);
    }
    load.SetClass("quiet", !home);
    label(document, "loadPlanet", home ? "Load" : "Load planet");

    show(document, "header", true);
    show(document, "home", home);
    show(document, "form", customSetup_);
    show(document, "actions", interactive_);
    show(document, "setup", setupVisible_);
    show(document, "guide", helpVisible_);
    show(document, "shade", helpVisible_);
    show(document, "newPlanet", !setupVisible_);
    show(document, "savePlanet", !setupVisible_ && displayedRun_ != 0U);
    show(document, "identity", !setupVisible_ && displayedRun_ != 0U);
    show(document, "stage", !setupVisible_);
    show(document, "waiting", !globeAvailable_);
    const bool inThreeDimensionalSurface = surfaceModeActive_ && !surfaceFlatMap_;
    show(document, "zoomOut", !inThreeDimensionalSurface);
    show(document, "zoomIn", !inThreeDimensionalSurface);
    show(document, "resetView", !inThreeDimensionalSurface);
    show(document, "flightMode", inThreeDimensionalSurface);
    show(document, "crosshair", inThreeDimensionalSurface && surfaceLookCaptured_ && !setupVisible_ && !helpVisible_);
    show(document, "localTerrainStatus", surfaceModeActive_ && globeAvailable_ && !setupVisible_);
    label(document, "localTerrain", surfaceModeActive_ ? "Orbit [Esc]" : "Land [L]");
    element(document, "localTerrain").SetClass("chosen", surfaceModeActive_);
    show(document, "navigation", globeAvailable_ && interactive_);
    show(document, "timeline", !setupVisible_ && displayedRun_ != 0U);
    show(document, "transport", interactive_);
    show(document, "details", inspectorVisible() && !setupVisible_);
    show(document, "setupSystem", inspectorVisible() && displayedRun_ == 0U);
    element(document, "guide").SetClass("setupDetails", setupVisible_);
    show(document, "inspection", globeAvailable_);
    show(document, "inspect", !setupVisible_ || displayedRun_ == 0U);
    element(document, "details").SetClass("setupDetails", displayedRun_ == 0U);
    element(document, "inspect").SetClass("chosen", inspectorVisible());
    element(document, "help").SetClass("chosen", helpVisible_);
    label(document, "inspect", globeAvailable_ ? "Inspector   [I]" : "System   [I]");
    if (!globeAvailable_ || inThreeDimensionalSurface) {
        show(document, "legend", false);
    }
    if (!inThreeDimensionalSurface || setupVisible_ || helpVisible_) {
        releaseSurfacePointerLock();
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
    }
    updateLayout();
}

void DiagnosticHud::showSetup(bool visible) {
    setupVisible_ = visible;
    customSetup_ = visible && displayedRun_ != 0U;
    if (visible) {
        helpVisible_ = false;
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

void DiagnosticHud::showHelp(bool visible) {
    helpVisible_ = visible;
    cancelPointerInteractions(true);
    updateLayout();
}

} // namespace derivean::application::ui
