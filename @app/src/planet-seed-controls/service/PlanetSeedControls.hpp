#pragma once

#include "planet-seed-controls/schema/PlanetSeedStep.hpp"

#include <RmlUi/Core/EventListener.h>
#include <optional>

namespace Rml {
class Element;
class ElementDocument;
} // namespace Rml

namespace derivean::application::ui {

class PlanetSeedControls final : public Rml::EventListener {
  public:
    ~PlanetSeedControls() override;
    bool attach(Rml::ElementDocument& document);
    void ProcessEvent(Rml::Event& event) override;
    [[nodiscard]] std::optional<PlanetSeedStep> takeStep() noexcept;

  private:
    Rml::Element* previous_ = nullptr;
    Rml::Element* next_ = nullptr;
    std::optional<PlanetSeedStep> pendingStep_;
};

} // namespace derivean::application::ui
