#include "planet-grid-controls/service/PlanetGridControls.hpp"

#include "world-grid/constant/Resolution.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <utility>

namespace derivean::application::ui {

namespace {
using Depth = PlanetGridControlAction::Depth;
constexpr std::array controls{
    std::pair{"planet-grid-level-standard", PlanetGridControlAction{.targetPanelWidth = world::standardPanelWidth}},
    std::pair{"planet-grid-level-high-detail", PlanetGridControlAction{.targetPanelWidth = world::detailedPanelWidth}},
    std::pair{"planet-grid-toggle-mesh", PlanetGridControlAction{.toggleGrid = true}},
    std::pair{"volume-outward", PlanetGridControlAction{.depth = Depth::Outward}},
    std::pair{"volume-inward", PlanetGridControlAction{.depth = Depth::Inward}},
    std::pair{"volume-outer-boundary", PlanetGridControlAction{.depth = Depth::OuterBoundary}},
    std::pair{"volume-inner-boundary", PlanetGridControlAction{.depth = Depth::InnerBoundary}},
    std::pair{"volume-top", PlanetGridControlAction{.depth = Depth::Top}},
    std::pair{"volume-surface", PlanetGridControlAction{.depth = Depth::Surface}},
    std::pair{"volume-center", PlanetGridControlAction{.depth = Depth::Center}},
};
} // namespace

PlanetGridControls::~PlanetGridControls() {
    for (auto* button : buttons_) {
        if (button) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool PlanetGridControls::attach(Rml::ElementDocument& document) {
    static_assert(std::tuple_size_v<decltype(buttons_)> == controls.size());
    for (std::size_t index = 0; index < controls.size(); ++index) {
        auto* button = document.GetElementById(controls[index].first);
        if (!button) {
            return false;
        }
        buttons_[index] = button;
        button->AddEventListener(Rml::EventId::Click, this);
    }
    return true;
}

void PlanetGridControls::ProcessEvent(Rml::Event& event) {
    for (std::size_t index = 0; index < controls.size(); ++index) {
        if (buttons_[index] == event.GetCurrentElement()) {
            pendingAction_ = controls[index].second;
            return;
        }
    }
}

std::optional<PlanetGridControlAction> PlanetGridControls::takeAction() noexcept {
    return std::exchange(pendingAction_, std::nullopt);
}

} // namespace derivean::application::ui
