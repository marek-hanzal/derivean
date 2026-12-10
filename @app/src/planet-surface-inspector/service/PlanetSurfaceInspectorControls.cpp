#include "planet-surface-inspector/service/PlanetSurfaceInspectorControls.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <algorithm>
#include <utility>

namespace derivean::application::ui {

PlanetSurfaceInspectorControls::~PlanetSurfaceInspectorControls() {
    for (auto* tab : tabs_) {
        if (tab) {
            tab->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool PlanetSurfaceInspectorControls::attach(Rml::ElementDocument& document) {
    header_ = document.GetElementById("surface-hud");
    inspector_ = document.GetElementById("surface-inspector");
    scroll_ = document.GetElementById("surface-inspector-scroll");
    constexpr std::array tabNames{
        "surface-inspect-location",
        "surface-inspect-planet",
        "surface-inspect-simulation",
    };
    constexpr std::array pageNames{
        "surface-inspector-location",
        "surface-inspector-planet",
        "surface-inspector-simulation",
    };
    for (std::size_t index = 0; index < tabs_.size(); ++index) {
        tabs_[index] = document.GetElementById(tabNames[index]);
        pages_[index] = document.GetElementById(pageNames[index]);
        if (!tabs_[index] || !pages_[index]) {
            return false;
        }
    }
    if (!header_ || !inspector_ || !scroll_) {
        return false;
    }
    for (auto* tab : tabs_) {
        tab->AddEventListener(Rml::EventId::Click, this);
    }
    return true;
}

void PlanetSurfaceInspectorControls::updateLayout(float viewportWidth) {
    constexpr float inlineClockMinimumWidth = 1100.0f;
    header_->SetClass("is-compact", viewportWidth < inlineClockMinimumWidth);
}

void PlanetSurfaceInspectorControls::toggle() {
    visible_ = !visible_;
    inspector_->SetProperty("display", visible_ ? "flex" : "none");
    visibilityChange_ = visible_;
}

std::optional<bool> PlanetSurfaceInspectorControls::takeVisibilityChange() noexcept {
    return std::exchange(visibilityChange_, std::nullopt);
}

void PlanetSurfaceInspectorControls::selectPage(std::size_t selection) {
    for (std::size_t index = 0; index < tabs_.size(); ++index) {
        tabs_[index]->SetClass("is-active", index == selection);
        pages_[index]->SetProperty("display", index == selection ? "block" : "none");
    }
    scroll_->SetScrollTop(0.0f);
}

void PlanetSurfaceInspectorControls::ProcessEvent(Rml::Event& event) {
    const auto* pressed = event.GetCurrentElement();
    if (const auto tab = std::ranges::find(tabs_, pressed); tab != tabs_.end()) {
        selectPage(static_cast<std::size_t>(tab - tabs_.begin()));
    }
}

} // namespace derivean::application::ui
