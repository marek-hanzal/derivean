#pragma once

#include "camera/schema/CameraState.hpp"
#include "planet-event-map/schema/PlanetEventMapAction.hpp"
#include "planet-event/schema/PlanetEvent.hpp"

#include <RmlUi/Core/EventListener.h>
#include <glm/vec2.hpp>
#include <span>
#include <vector>

namespace Rml {
class Element;
class ElementDocument;
} // namespace Rml

namespace derivean::application {

class PlanetEventMapControls final : public Rml::EventListener {
  public:
    ~PlanetEventMapControls() override;
    bool initialize(Rml::ElementDocument& document);

    void publish(bool opened, const engine::camera::CameraState& camera, glm::vec2 viewportSizePixels,
                 float displayDensity, std::span<const engine::planetEvent::PlanetEvent> events,
                 double frameDeltaSeconds = 0.0);
    [[nodiscard]] std::optional<PlanetEventMapAction> takeAction() noexcept;
    void ProcessEvent(Rml::Event& event) override;

  private:
    struct EventPin {
        Rml::Element* button;
        std::vector<std::string> eventIdentifiers;
    };

    void publishDetail(std::span<const engine::planetEvent::PlanetEvent* const> visible);
    void clearSelection();

    Rml::Element* panel_ = nullptr;
    Rml::Element* pins_ = nullptr;
    Rml::Element* popup_ = nullptr;
    std::vector<EventPin> eventPins_;
    std::vector<std::string> focusTargets_;
    std::vector<std::string> selectedGroup_;
    std::string focusedIdentifier_;
    std::string selectedIdentifier_;
    std::string popupMarkup_;
    std::optional<PlanetEventMapAction> action_;
    bool showFractures_ = false;
    bool showMovement_ = false;
    bool hadMatchingEvents_ = false;
    bool autoFocusPending_ = false;
    double autoFocusCountdownSeconds_ = 0.0;
};

} // namespace derivean::application
