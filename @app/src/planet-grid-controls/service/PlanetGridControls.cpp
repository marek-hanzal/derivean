#include "planet-grid-controls/service/PlanetGridControls.hpp"

#include "sphere/constant/PlanetaryGridResolution.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

PlanetGridControls::~PlanetGridControls() {
    if (coarseLevelButton_) coarseLevelButton_->RemoveEventListener(Rml::EventId::Click, this);
    if (standardLevelButton_) standardLevelButton_->RemoveEventListener(Rml::EventId::Click, this);
    if (highDetailLevelButton_) highDetailLevelButton_->RemoveEventListener(Rml::EventId::Click, this);
    if (toggleVoronoiGridButton_) toggleVoronoiGridButton_->RemoveEventListener(Rml::EventId::Click, this);
    if (toggleVectorOverlayButton_) toggleVectorOverlayButton_->RemoveEventListener(Rml::EventId::Click, this);
    if (toggleEdgeOverlayButton_) toggleEdgeOverlayButton_->RemoveEventListener(Rml::EventId::Click, this);
}

bool PlanetGridControls::attach(Rml::ElementDocument& document) {
    coarseLevelButton_ = document.GetElementById("planet-grid-level-coarse");
    standardLevelButton_ = document.GetElementById("planet-grid-level-standard");
    highDetailLevelButton_ = document.GetElementById("planet-grid-level-high-detail");
    toggleVoronoiGridButton_ = document.GetElementById("planet-grid-toggle-mesh");
    toggleVectorOverlayButton_ = document.GetElementById("planet-grid-toggle-vectors");
    toggleEdgeOverlayButton_ = document.GetElementById("planet-grid-toggle-edges");
    if (!coarseLevelButton_ || !standardLevelButton_ || !highDetailLevelButton_ ||
        !toggleVoronoiGridButton_ || !toggleVectorOverlayButton_ || !toggleEdgeOverlayButton_) {
        return false;
    }
    coarseLevelButton_->AddEventListener(Rml::EventId::Click, this);
    standardLevelButton_->AddEventListener(Rml::EventId::Click, this);
    highDetailLevelButton_->AddEventListener(Rml::EventId::Click, this);
    toggleVoronoiGridButton_->AddEventListener(Rml::EventId::Click, this);
    toggleVectorOverlayButton_->AddEventListener(Rml::EventId::Click, this);
    toggleEdgeOverlayButton_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void PlanetGridControls::ProcessEvent(Rml::Event& event) {
    auto* source = event.GetCurrentElement();
    if (source == coarseLevelButton_) {
        pendingAction_ = PlanetGridControlAction{
            .targetSubdivisionLevel = simulation::sphere::coarsePostImpactSubdivisionLevel,
        };
    } else if (source == standardLevelButton_) {
        pendingAction_ = PlanetGridControlAction{
            .targetSubdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel,
        };
    } else if (source == highDetailLevelButton_) {
        pendingAction_ = PlanetGridControlAction{
            .targetSubdivisionLevel = simulation::sphere::highDetailPlanetarySubdivisionLevel,
        };
    } else if (source == toggleVoronoiGridButton_) {
        pendingAction_ = PlanetGridControlAction{.toggleVoronoiGrid = true};
    } else if (source == toggleVectorOverlayButton_) {
        pendingAction_ = PlanetGridControlAction{.toggleVectorOverlay = true};
    } else if (source == toggleEdgeOverlayButton_) {
        pendingAction_ = PlanetGridControlAction{.toggleEdgeOverlay = true};
    }
}

std::optional<PlanetGridControlAction> PlanetGridControls::takeAction() noexcept {
    return std::exchange(pendingAction_, std::nullopt);
}

} // namespace derivean::application::ui
