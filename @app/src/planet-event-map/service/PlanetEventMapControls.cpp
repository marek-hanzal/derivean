#include "planet-event-map/service/PlanetEventMapControls.hpp"

#include "planet-event-cluster/fn/ClusterPlanetEvents.hpp"
#include "planet-event-map/fn/FormatPlanetEventDetail.hpp"
#include "planet-event/fn/QueryPlanetEvents.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <algorithm>
#include <charconv>
#include <format>
#include <utility>

namespace derivean::application {

namespace {

constexpr float clusterDiameterDensityIndependentPixels = 34.0f;
constexpr double autoFocusDebounceSeconds = 0.25;

void replaceMarkup(Rml::Element& element, std::string& cached, std::string markup) {
    if (cached == markup) {
        return;
    }
    cached = std::move(markup);
    element.SetInnerRML(cached);
}

std::optional<std::size_t> readButtonIndex(std::string_view identifier, std::string_view prefix, std::size_t size) {
    if (!identifier.starts_with(prefix)) {
        return std::nullopt;
    }
    identifier.remove_prefix(prefix.size());
    std::size_t index = 0;
    const auto* end = identifier.data() + identifier.size();
    const auto parsed = std::from_chars(identifier.data(), identifier.data() + identifier.size(), index);
    if (parsed.ec != std::errc{} || parsed.ptr != end || index >= size) {
        return std::nullopt;
    }
    return index;
}

} // namespace

PlanetEventMapControls::~PlanetEventMapControls() {
    for (auto* element : {panel_, pins_, popup_}) {
        if (element) {
            element->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool PlanetEventMapControls::initialize(Rml::ElementDocument& document) {
    panel_ = document.GetElementById("planet-event-panel");
    pins_ = document.GetElementById("planet-event-pins");
    popup_ = document.GetElementById("planet-event-popup");
    if (!panel_ || !pins_ || !popup_) {
        return false;
    }
    for (auto* element : {panel_, pins_, popup_}) {
        element->AddEventListener(Rml::EventId::Click, this);
    }
    return true;
}

void PlanetEventMapControls::clearSelection() {
    selectedGroup_.clear();
    selectedIdentifier_.clear();
}

void PlanetEventMapControls::publish(bool opened, const engine::camera::CameraState& camera,
                                     glm::vec2 viewportSizePixels, float displayDensity,
                                     std::span<const engine::planetEvent::PlanetEvent> events,
                                     double frameDeltaSeconds) {
    focusTargets_.clear();
    if (!opened) {
        clearSelection();
        hadMatchingEvents_ = false;
        autoFocusPending_ = false;
        autoFocusCountdownSeconds_ = 0.0;
        pins_->SetProperty("display", "none");
        popup_->SetProperty("display", "none");
        return;
    }
    using enum engine::planetEvent::PlanetEventKind;
    std::vector<const engine::planetEvent::PlanetEvent*> matching;
    if (showFractures_) {
        const auto fractures = engine::planetEvent::queryPlanetEvents(events, 0.001, CrustFracture, false);
        matching.insert(matching.end(), fractures.begin(), fractures.end());
    }
    if (showMovement_) {
        const auto movement = engine::planetEvent::queryPlanetEvents(
            events, engine::surfaceExplorer::surfaceVoxelHeightMeters, TerrainMovement, true);
        matching.insert(matching.end(), movement.begin(), movement.end());
    }
    const bool hasMatchingNow = !matching.empty();
    if ((showFractures_ || showMovement_) && hasMatchingNow && !hadMatchingEvents_ && !autoFocusPending_) {
        autoFocusPending_ = true;
        autoFocusCountdownSeconds_ = autoFocusDebounceSeconds;
    }
    hadMatchingEvents_ = hasMatchingNow;

    const float aspectRatio = viewportSizePixels.y > 0.0f ? (viewportSizePixels.x / viewportSizePixels.y) : 1.0f;
    const auto clusters = clusterPlanetEvents(matching, camera, aspectRatio, viewportSizePixels,
                                              clusterDiameterDensityIndependentPixels * displayDensity);
    std::vector<const engine::planetEvent::PlanetEvent*> visible;
    auto previousPins = std::exchange(eventPins_, {});
    eventPins_.reserve(clusters.size());
    for (const auto& cluster : clusters) {
        std::vector<std::string> identifiers;
        identifiers.reserve(cluster.events.size());
        for (const auto* event : cluster.events) {
            identifiers.push_back(event->identifier);
            visible.push_back(event);
        }
        // Keep the active RmlUi button alive as the globe moves. A group that changes
        // membership gets a new button so releasing a stale press cannot open it.
        const auto previous = std::ranges::find(previousPins, identifiers, &EventPin::eventIdentifiers);
        Rml::Element* button;
        if (previous != previousPins.end()) {
            button = std::exchange(previous->button, nullptr);
        } else {
            auto element = pins_->GetOwnerDocument()->CreateElement("button");
            if (!element) {
                continue;
            }
            const auto count = identifiers.size();
            element->SetClass("planet-event-pin", true);
            element->SetInnerRML(count > 1 ? std::to_string(count) : "&#9679;");
            button = pins_->AppendChild(std::move(element));
        }
        const auto identifier = std::format("planet-event-pin-{}", eventPins_.size());
        if (button->GetId() != identifier) {
            button->SetId(identifier);
        }
        button->SetProperty("left", std::format("{:.0f}px", cluster.position.x));
        button->SetProperty("top", std::format("{:.0f}px", cluster.position.y));
        eventPins_.push_back({button, std::move(identifiers)});
    }
    for (const auto& pin : previousPins) {
        if (pin.button) {
            pins_->RemoveChild(pin.button);
        }
    }
    std::vector<glm::dvec3> directions;
    for (const auto* event : matching) {
        if (std::ranges::find(directions, event->surfaceDirection) != directions.end()) {
            continue;
        }
        directions.push_back(event->surfaceDirection);
        focusTargets_.push_back(event->identifier);
    }
    pins_->SetProperty("display", "block");

    if (auto* fracturesButton = panel_->GetElementById("planet-event-fractures")) {
        fracturesButton->SetClass("is-active", showFractures_);
    }
    if (auto* movementButton = panel_->GetElementById("planet-event-movement")) {
        movementButton->SetClass("is-active", showMovement_);
    }

    if (autoFocusPending_) {
        if ((!showFractures_ && !showMovement_) || focusTargets_.empty()) {
            autoFocusPending_ = false;
            autoFocusCountdownSeconds_ = 0.0;
        } else {
            autoFocusCountdownSeconds_ -= std::max(0.0, frameDeltaSeconds);
            if (autoFocusCountdownSeconds_ <= 0.0) {
                autoFocusPending_ = false;
                autoFocusCountdownSeconds_ = 0.0;
                if (visible.empty()) {
                    focusedIdentifier_ = focusTargets_.front();
                    action_ = PlanetEventMapAction{PlanetEventMapAction::Kind::Focus, focusedIdentifier_};
                }
            }
        }
    }

    publishDetail(visible);
}

void PlanetEventMapControls::publishDetail(std::span<const engine::planetEvent::PlanetEvent* const> visible) {
    const auto findVisible = [&](std::string_view identifier) -> const engine::planetEvent::PlanetEvent* {
        const auto iterator = std::ranges::find_if(visible, [&](const auto* item) {
            return item->identifier == identifier;
        });
        return iterator != visible.end() ? *iterator : nullptr;
    };
    std::string details;
    std::vector<std::string> remaining;
    for (const auto& identifier : selectedGroup_) {
        if (findVisible(identifier) != nullptr) {
            remaining.push_back(identifier);
        }
    }
    selectedGroup_ = std::move(remaining);
    if (std::ranges::find(selectedGroup_, selectedIdentifier_) == selectedGroup_.end()) {
        selectedIdentifier_ = selectedGroup_.size() == 1 ? selectedGroup_.front() : std::string{};
    }
    if (const auto* selected = selectedIdentifier_.empty() ? nullptr : findVisible(selectedIdentifier_)) {
        details = formatPlanetEventDetail(*selected);
    } else if (!selectedGroup_.empty()) {
        details = "<div class='panel-heading'>Events in this group</div>";
        for (std::size_t index = 0; index < selectedGroup_.size(); ++index) {
            details +=
                std::format("<button id='planet-event-detail-{}' class='time-jump-button map-layer-button'>{}</button>",
                            index, findVisible(selectedGroup_[index])->title);
        }
        details += "<button id='planet-event-close' class='time-jump-button map-layer-button'>Close</button>";
    }
    popup_->SetProperty("display", details.empty() ? "none" : "block");
    replaceMarkup(*popup_, popupMarkup_, std::move(details));
}

void PlanetEventMapControls::ProcessEvent(Rml::Event& event) {
    const std::string_view identifier = event.GetTargetElement()->GetId();
    const auto toggleFilter = [&](bool& filterFlag, bool otherActive) noexcept {
        filterFlag = !filterFlag;
        if (filterFlag) {
            autoFocusPending_ = true;
            autoFocusCountdownSeconds_ = autoFocusDebounceSeconds;
        } else if (!otherActive) {
            autoFocusPending_ = false;
            autoFocusCountdownSeconds_ = 0.0;
        }
    };
    if (identifier == "planet-event-fractures") {
        toggleFilter(showFractures_, showMovement_);
    } else if (identifier == "planet-event-movement") {
        toggleFilter(showMovement_, showFractures_);
    } else if (identifier == "planet-event-close") {
        clearSelection();
    } else if (identifier == "planet-event-visit" && !selectedIdentifier_.empty()) {
        action_ = PlanetEventMapAction{PlanetEventMapAction::Kind::Visit, selectedIdentifier_};
    } else if (const auto cluster = readButtonIndex(identifier, "planet-event-pin-", eventPins_.size())) {
        selectedGroup_ = eventPins_[*cluster].eventIdentifiers;
        selectedIdentifier_.clear();
    } else if (const auto detail = readButtonIndex(identifier, "planet-event-detail-", selectedGroup_.size())) {
        selectedIdentifier_ = selectedGroup_[*detail];
    }
}

std::optional<PlanetEventMapAction> PlanetEventMapControls::takeAction() noexcept {
    return std::exchange(action_, std::nullopt);
}

} // namespace derivean::application
