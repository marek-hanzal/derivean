#pragma once

#include <RmlUi/Core/EventListener.h>

namespace Rml {
class Element;
class ElementDocument;
} // namespace Rml

namespace derivean::application::ui {

class PlanetLandingControls final : public Rml::EventListener {
  public:
    ~PlanetLandingControls() override;
    bool attach(Rml::ElementDocument& document);
    void ProcessEvent(Rml::Event& event) override;
    [[nodiscard]] bool takeContinueGenerationRequested() noexcept;

  private:
    Rml::Element* continueGenerationButton_ = nullptr;
    bool continueGenerationRequested_ = false;
};

} // namespace derivean::application::ui
