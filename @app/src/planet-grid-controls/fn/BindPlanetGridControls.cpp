#include "ui/service/DiagnosticHud.hpp"

#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <format>
#include <memory>
#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializePlanetGridControls() {
    if (!document_) return false;
    auto controls = std::make_unique<PlanetGridControls>();
    if (!controls->attach(*document_)) return false;
    planetGridControls_ = std::move(controls);
    return true;
}

std::optional<PlanetGridControlAction> DiagnosticHud::takePlanetGridControlAction() noexcept {
    return planetGridControls_ ? planetGridControls_->takeAction() : std::nullopt;
}

void DiagnosticHud::publishPlanetGridControls(
    bool visible,
    std::uint32_t activeSubdivisionLevel,
    std::size_t cellCount,
    std::size_t edgeCount,
    bool showRegionGrid,
    bool showVectorOverlay,
    bool showEdgeOverlay
) {
    if (!document_) return;
    auto* panel = document_->GetElementById("planet-grid-panel");
    if (!panel) return;
    panel->SetProperty("display", visible ? "block" : "none");
    if (!visible) return;

    const auto summary = std::format("{} cells · {} edges", cellCount, edgeCount);
    setDocumentElementText(*document_, "planet-grid-summary", summary.c_str());

    if (auto* button = document_->GetElementById("planet-grid-level-coarse")) {
        button->SetClass("is-active", activeSubdivisionLevel == simulation::sphere::coarsePostImpactSubdivisionLevel);
    }
    if (auto* button = document_->GetElementById("planet-grid-level-standard")) {
        button->SetClass("is-active", activeSubdivisionLevel == simulation::sphere::standardPlanetarySubdivisionLevel);
    }
    if (auto* button = document_->GetElementById("planet-grid-level-high-detail")) {
        button->SetClass("is-active", activeSubdivisionLevel == simulation::sphere::highDetailPlanetarySubdivisionLevel);
    }
    if (auto* button = document_->GetElementById("planet-grid-toggle-mesh")) {
        button->SetClass("is-active", showRegionGrid);
    }
    if (auto* button = document_->GetElementById("planet-grid-toggle-vectors")) {
        button->SetClass("is-active", showVectorOverlay);
    }
    if (auto* button = document_->GetElementById("planet-grid-toggle-edges")) {
        button->SetClass("is-active", showEdgeOverlay);
    }
}

} // namespace derivean::application::ui
