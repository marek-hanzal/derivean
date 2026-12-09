#pragma once

#include "thermal-buoyancy-inspector/schema/ThermalBuoyancyReference.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class ThermalCirculationControls final : public Rml::EventListener {
public:
    ThermalCirculationControls(Rml::ElementDocument& document, ThermalBuoyancyReference reference);
    ~ThermalCirculationControls() override;

    ThermalCirculationControls(const ThermalCirculationControls&) = delete;
    ThermalCirculationControls& operator=(const ThermalCirculationControls&) = delete;

    bool attach();
    void ProcessEvent(Rml::Event& event) override;

private:
    bool select(std::size_t caseIndex, std::size_t checkpointIndex);

    Rml::ElementDocument& document_;
    ThermalBuoyancyReference reference_;
    std::array<Rml::Element*, 3> caseButtons_{};
    std::array<Rml::Element*, 7> checkpointButtons_{};
    std::size_t caseIndex_ = 0;
    std::size_t checkpointIndex_ = 0;
};

} // namespace derivean::application::ui
