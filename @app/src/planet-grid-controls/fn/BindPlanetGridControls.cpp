#include "ui/service/DiagnosticHud.hpp"

#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-grid/constant/Resolution.hpp"

#include <format>
#include <memory>
#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializePlanetGridControls() {
    if (!document_) {
        return false;
    }
    auto controls = std::make_unique<PlanetGridControls>();
    if (!controls->attach(*document_)) {
        return false;
    }
    planetGridControls_ = std::move(controls);
    return true;
}

std::optional<PlanetGridControlAction> DiagnosticHud::takePlanetGridControlAction() noexcept {
    return planetGridControls_ ? planetGridControls_->takeAction() : std::nullopt;
}

void DiagnosticHud::publishPlanetGridControls(bool visible, std::uint32_t activePanelWidth, std::size_t cellCount,
                                              bool showRegionGrid) {
    if (!document_) {
        return;
    }
    for (const char* identifier : {"planet-grid-panel", "planet-mesh-controls"}) {
        if (auto* panel = document_->GetElementById(identifier)) {
            panel->SetProperty("display", visible ? "block" : "none");
        }
    }
    if (!visible) {
        return;
    }

    const auto summary = std::format("{} cells · 6 × {} × {}", cellCount, activePanelWidth, activePanelWidth);
    setDocumentElementText(*document_, "planet-grid-summary", summary.c_str());

    if (auto* button = document_->GetElementById("planet-grid-level-standard")) {
        button->SetClass("is-active", activePanelWidth == world::standardPanelWidth);
    }
    if (auto* button = document_->GetElementById("planet-grid-level-high-detail")) {
        button->SetClass("is-active", activePanelWidth == world::detailedPanelWidth);
    }
    if (auto* button = document_->GetElementById("planet-grid-toggle-mesh")) {
        button->SetClass("is-active", showRegionGrid);
    }
}

} // namespace derivean::application::ui
