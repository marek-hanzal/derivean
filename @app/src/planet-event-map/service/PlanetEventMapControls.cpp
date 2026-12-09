#include "planet-event-map/service/PlanetEventMapControls.hpp"

#include "planet-event-cluster/fn/ClusterPlanetEvents.hpp"
#include "planet-event-map/fn/FormatPlanetEventDetail.hpp"
#include "planet-event/fn/QueryPlanetEvents.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <algorithm>
#include <array>
#include <charconv>
#include <format>
#include <utility>

namespace derivean::application {

namespace {

constexpr std::array minimumSurfaceSteps{
    engine::surfaceExplorer::surfaceVoxelHeightMeters, 1.0, 5.0,
};
constexpr float clusterDiameterDp = 34.0f;

void replaceMarkup(Rml::Element& element, std::string& cached, std::string markup) {
    if (cached == markup) return;
    cached = std::move(markup);
    element.SetInnerRML(cached);
}

std::optional<std::size_t> readButtonIndex(std::string_view identifier, std::string_view prefix, std::size_t size) {
    if (!identifier.starts_with(prefix)) return std::nullopt;
    identifier.remove_prefix(prefix.size());
    std::size_t index = 0;
    const auto* end = identifier.data() + identifier.size();
    const auto parsed = std::from_chars(identifier.data(), end, index);
    if (parsed.ec != std::errc{} || parsed.ptr != end || index >= size) return std::nullopt;
    return index;
}

} // namespace

PlanetEventMapControls::~PlanetEventMapControls() {
    for (auto* element : {panel_, pins_, popup_}) {
        if (element) element->RemoveEventListener(Rml::EventId::Click, this);
    }
}

bool PlanetEventMapControls::initialize(Rml::ElementDocument& document) {
    panel_ = document.GetElementById("planet-event-panel");
    pins_ = document.GetElementById("planet-event-pins");
    popup_ = document.GetElementById("planet-event-popup");
    if (!panel_ || !pins_ || !popup_) return false;
    for (auto* element : {panel_, pins_, popup_}) element->AddEventListener(Rml::EventId::Click, this);
    return true;
}

void PlanetEventMapControls::clearSelection() {
    selectedGroup_.clear();
    selectedIdentifier_.clear();
}

void PlanetEventMapControls::publish(bool opened, const engine::camera::CameraState& camera,
    glm::vec2 viewportSizePixels, float displayDensity, std::span<const engine::planetEvent::PlanetEvent> events) {
    clusters_.clear();
    focusTargets_.clear();
    if (!opened) {
        clearSelection();
        pins_->SetProperty("display", "none");
        popup_->SetProperty("display", "none");
        return;
    }
    using enum engine::planetEvent::PlanetEventKind;
    std::vector<const engine::planetEvent::PlanetEvent*> matching;
    if (showFractures_ || showMovement_) {
        matching = engine::planetEvent::queryPlanetEvents(events, minimumSurfaceSteps[minimumStepChoice_], std::nullopt, true);
        std::erase_if(matching, [&](const auto* event) {
            return event->kind == CrustFracture ? !showFractures_ : !showMovement_;
        });
    }
    const auto clusters = clusterPlanetEvents(matching, camera, viewportSizePixels.x / viewportSizePixels.y,
        viewportSizePixels, clusterDiameterDp * displayDensity);
    std::vector<const engine::planetEvent::PlanetEvent*> visible;
    std::string markup;
    for (const auto& cluster : clusters) {
        const auto count = cluster.events.size();
        markup += std::format(
            "<button id='planet-event-pin-{}' class='planet-event-pin' style='left: {:.0f}px; top: {:.0f}px;'>{}</button>",
            clusters_.size(), cluster.position.x, cluster.position.y, count > 1 ? std::to_string(count) : "&#9679;");
        auto& identifiers = clusters_.emplace_back();
        for (const auto* event : cluster.events) {
            identifiers.push_back(event->identifier);
            visible.push_back(event);
        }
    }
    std::vector<glm::dvec3> directions;
    for (const auto* event : matching) {
        if (std::ranges::find(directions, event->surfaceDirection) != directions.end()) continue;
        directions.push_back(event->surfaceDirection);
        focusTargets_.push_back(event->identifier);
    }
    pins_->SetProperty("display", "block");
    replaceMarkup(*pins_, pinMarkup_, std::move(markup));

    panel_->GetElementById("planet-event-fractures")->SetClass("is-active", showFractures_);
    panel_->GetElementById("planet-event-movement")->SetClass("is-active", showMovement_);
    for (std::size_t choice = 0; choice < minimumSurfaceSteps.size(); ++choice) {
        panel_->GetElementById("planet-event-threshold-" + std::to_string(choice))->SetClass("is-active", minimumStepChoice_ == choice);
    }
    auto* focus = panel_->GetElementById("planet-event-focus");
    const auto focusText = visible.size() == matching.size() ? std::format("Find on map ({})", matching.size()) :
        std::format("Find on map ({} / {})", visible.size(), matching.size());
    if (focus->GetInnerRML() != focusText) focus->SetInnerRML(focusText);
    if (matching.empty()) focus->SetAttribute("disabled", true);
    else focus->RemoveAttribute("disabled");
    publishDetail(visible);
}

void PlanetEventMapControls::publishDetail(std::span<const engine::planetEvent::PlanetEvent* const> visible) {
    std::string details;
    std::vector<std::string> remaining;
    for (const auto& identifier : selectedGroup_) {
        const auto found = std::ranges::find_if(visible, [&](const auto* event) { return event->identifier == identifier; });
        if (found != visible.end()) remaining.push_back(identifier);
    }
    selectedGroup_ = std::move(remaining);
    if (std::ranges::find(selectedGroup_, selectedIdentifier_) == selectedGroup_.end()) {
        selectedIdentifier_ = selectedGroup_.size() == 1 ? selectedGroup_.front() : std::string{};
    }
    if (!selectedIdentifier_.empty()) {
        const auto event = std::ranges::find_if(visible, [&](const auto* item) { return item->identifier == selectedIdentifier_; });
        details = formatPlanetEventDetail(**event);
    } else if (!selectedGroup_.empty()) {
        details = "<div class='panel-heading'>Events in this group</div>";
        for (std::size_t index = 0; index < selectedGroup_.size(); ++index) {
            const auto event = std::ranges::find_if(visible, [&](const auto* item) { return item->identifier == selectedGroup_[index]; });
            details += std::format("<button id='planet-event-detail-{}' class='time-jump-button map-layer-button'>{}</button>",
                index, (*event)->title);
        }
        details += "<button id='planet-event-close' class='time-jump-button map-layer-button'>Close</button>";
    }
    popup_->SetProperty("display", details.empty() ? "none" : "block");
    replaceMarkup(*popup_, popupMarkup_, std::move(details));
}

void PlanetEventMapControls::ProcessEvent(Rml::Event& event) {
    const std::string_view identifier = event.GetTargetElement()->GetId();
    if (identifier == "planet-event-fractures") showFractures_ = !showFractures_;
    else if (identifier == "planet-event-movement") showMovement_ = !showMovement_;
    else if (identifier == "planet-event-close") clearSelection();
    else if (identifier == "planet-event-visit" && !selectedIdentifier_.empty()) {
        action_ = PlanetEventMapAction{PlanetEventMapAction::Kind::Visit, selectedIdentifier_};
    } else if (identifier == "planet-event-focus" && !focusTargets_.empty()) {
        auto focus = std::ranges::find(focusTargets_, focusedIdentifier_);
        if (focus == focusTargets_.end() || ++focus == focusTargets_.end()) focus = focusTargets_.begin();
        focusedIdentifier_ = *focus;
        action_ = PlanetEventMapAction{PlanetEventMapAction::Kind::Focus, focusedIdentifier_};
    } else if (const auto choice = readButtonIndex(identifier, "planet-event-threshold-", minimumSurfaceSteps.size())) {
        minimumStepChoice_ = *choice;
    } else if (const auto cluster = readButtonIndex(identifier, "planet-event-pin-", clusters_.size())) {
        selectedGroup_ = clusters_[*cluster];
        selectedIdentifier_.clear();
    } else if (const auto detail = readButtonIndex(identifier, "planet-event-detail-", selectedGroup_.size())) {
        selectedIdentifier_ = selectedGroup_[*detail];
    }
}

std::optional<PlanetEventMapAction> PlanetEventMapControls::takeAction() noexcept {
    return std::exchange(action_, std::nullopt);
}

} // namespace derivean::application
