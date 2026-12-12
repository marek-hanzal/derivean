#pragma once

#include "planet-grid-controls/schema/PlanetGridControlAction.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>
#include <optional>

namespace Rml {
class Element;
class ElementDocument;
} // namespace Rml

namespace derivean::application::ui {

class PlanetGridControls final : public Rml::EventListener {
  public:
    ~PlanetGridControls() override;
    bool attach(Rml::ElementDocument& document);
    void ProcessEvent(Rml::Event& event) override;
    [[nodiscard]] std::optional<PlanetGridControlAction> takeAction() noexcept;

  private:
    std::array<Rml::Element*, 10> buttons_{};
    std::optional<PlanetGridControlAction> pendingAction_;
};

} // namespace derivean::application::ui
