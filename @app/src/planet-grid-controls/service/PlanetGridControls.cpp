#include "planet-grid-controls/service/PlanetGridControls.hpp"

#include "sphere/constant/PlanetaryGridResolution.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

PlanetGridControls::~PlanetGridControls() {
    if (standardLevelButton_) {
        standardLevelButton_->RemoveEventListener(Rml::EventId::Click, this);
    }
    if (highDetailLevelButton_) {
        highDetailLevelButton_->RemoveEventListener(Rml::EventId::Click, this);
    }
    if (toggleVoronoiGridButton_) {
        toggleVoronoiGridButton_->RemoveEventListener(Rml::EventId::Click, this);
    }
}

bool PlanetGridControls::attach(Rml::ElementDocument& document) {
    standardLevelButton_ = document.GetElementById("planet-grid-level-standard");
    highDetailLevelButton_ = document.GetElementById("planet-grid-level-high-detail");
    toggleVoronoiGridButton_ = document.GetElementById("planet-grid-toggle-mesh");
    if (!standardLevelButton_ || !highDetailLevelButton_ || !toggleVoronoiGridButton_) {
        return false;
    }
    standardLevelButton_->AddEventListener(Rml::EventId::Click, this);
    highDetailLevelButton_->AddEventListener(Rml::EventId::Click, this);
    toggleVoronoiGridButton_->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void PlanetGridControls::ProcessEvent(Rml::Event& event) {
    auto* source = event.GetCurrentElement();
    if (source == standardLevelButton_) {
        pendingAction_ = PlanetGridControlAction{
            .targetSubdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel,
        };
    } else if (source == highDetailLevelButton_) {
        pendingAction_ = PlanetGridControlAction{
            .targetSubdivisionLevel = simulation::sphere::highDetailPlanetarySubdivisionLevel,
        };
    } else if (source == toggleVoronoiGridButton_) {
        pendingAction_ = PlanetGridControlAction{.toggleVoronoiGrid = true};
    }
}

std::optional<PlanetGridControlAction> PlanetGridControls::takeAction() noexcept {
    return std::exchange(pendingAction_, std::nullopt);
}

} // namespace derivean::application::ui
