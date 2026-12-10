#pragma once

#include "planet-grid-controls/schema/PlanetGridControlAction.hpp"

#include <RmlUi/Core/EventListener.h>
#include <optional>

namespace Rml { class Element; class ElementDocument; }

namespace derivean::application::ui {

class PlanetGridControls final : public Rml::EventListener {
public:
    ~PlanetGridControls() override;
    bool attach(Rml::ElementDocument& document);
    void ProcessEvent(Rml::Event& event) override;
    [[nodiscard]] std::optional<PlanetGridControlAction> takeAction() noexcept;

private:
    Rml::Element* coarseLevelButton_ = nullptr;
    Rml::Element* standardLevelButton_ = nullptr;
    Rml::Element* highDetailLevelButton_ = nullptr;
    Rml::Element* toggleVoronoiGridButton_ = nullptr;
    Rml::Element* toggleVectorOverlayButton_ = nullptr;
    Rml::Element* toggleEdgeOverlayButton_ = nullptr;
    std::optional<PlanetGridControlAction> pendingAction_;
};

} // namespace derivean::application::ui
