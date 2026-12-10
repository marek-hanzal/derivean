#pragma once

#include "post-impact-origin-inspector/schema/ImpactSeedStep.hpp"

#include <RmlUi/Core/EventListener.h>
#include <optional>

namespace Rml {
class Element;
class ElementDocument;
} // namespace Rml

namespace derivean::application::ui {

class ImpactSeedControls final : public Rml::EventListener {
  public:
    ~ImpactSeedControls() override;
    bool attach(Rml::ElementDocument& document);
    void ProcessEvent(Rml::Event& event) override;
    [[nodiscard]] std::optional<ImpactSeedStep> takeStep() noexcept;

  private:
    Rml::Element* previous_ = nullptr;
    Rml::Element* next_ = nullptr;
    std::optional<ImpactSeedStep> pendingStep_;
};

} // namespace derivean::application::ui
