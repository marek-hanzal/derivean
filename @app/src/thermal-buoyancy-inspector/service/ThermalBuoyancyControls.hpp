#pragma once

#include "thermal-buoyancy-inspector/schema/ThermalBuoyancyReference.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class ThermalBuoyancyControls final : public Rml::EventListener {
public:
    ThermalBuoyancyControls(Rml::ElementDocument& document, ThermalBuoyancyReference reference);
    ~ThermalBuoyancyControls() override;

    ThermalBuoyancyControls(const ThermalBuoyancyControls&) = delete;
    ThermalBuoyancyControls& operator=(const ThermalBuoyancyControls&) = delete;

    bool attach();
    void ProcessEvent(Rml::Event& event) override;

private:
    bool selectSample(std::size_t sampleIndex);

    Rml::ElementDocument& document_;
    ThermalBuoyancyReference reference_;
    std::array<Rml::Element*, 3> buttons_{};
};

} // namespace derivean::application::ui
