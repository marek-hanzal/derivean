#pragma once

#include "granular-slope/schema/GranularSlopeReadings.hpp"
#include "granular-slope/schema/GranularSlopeState.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class GranularSlopeControls final : public Rml::EventListener {
public:
    explicit GranularSlopeControls(Rml::ElementDocument& document) noexcept;
    ~GranularSlopeControls() override;

    GranularSlopeControls(const GranularSlopeControls&) = delete;
    GranularSlopeControls& operator=(const GranularSlopeControls&) = delete;

    bool attach();
    void ProcessEvent(Rml::Event& event) override;

private:
    bool prepare(bool steep);
    bool relax();

    Rml::ElementDocument& document_;
    std::array<Rml::Element*, 4> buttons_{};
    simulation::granularSlope::GranularSlopeState state_{};
    simulation::granularSlope::GranularSlopeReadings initial_{};
    double initialLeftMassKilograms_ = 0.0;
    bool steep_ = false;
};

} // namespace derivean::application::ui
