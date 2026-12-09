#pragma once

#include "granular-pile/schema/GranularPileState.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class GranularPileControls final : public Rml::EventListener {
public:
    explicit GranularPileControls(Rml::ElementDocument& document) noexcept;
    ~GranularPileControls() override;

    GranularPileControls(const GranularPileControls&) = delete;
    GranularPileControls& operator=(const GranularPileControls&) = delete;

    bool attach();
    void ProcessEvent(Rml::Event& event) override;

private:
    bool prepare(bool steep);
    bool relax();

    Rml::ElementDocument& document_;
    std::array<Rml::Element*, 4> buttons_{};
    simulation::granularPile::GranularPileState state_{};
    simulation::granularPile::GranularPileState initial_{};
    bool steep_ = false;
};

} // namespace derivean::application::ui
