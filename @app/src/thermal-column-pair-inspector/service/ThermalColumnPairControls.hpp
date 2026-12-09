#pragma once

#include "thermal-column-pair/schema/ThermalColumnPairConfiguration.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class ThermalColumnPairControls final : public Rml::EventListener {
public:
    explicit ThermalColumnPairControls(Rml::ElementDocument& document);
    ~ThermalColumnPairControls() override;

    ThermalColumnPairControls(const ThermalColumnPairControls&) = delete;
    ThermalColumnPairControls& operator=(const ThermalColumnPairControls&) = delete;

    bool attach();
    void ProcessEvent(Rml::Event& event) override;

private:
    bool showAge(double elapsedSeconds);

    Rml::ElementDocument& document_;
    simulation::thermalColumnPair::ThermalColumnPairConfiguration configuration_;
    std::array<Rml::Element*, 4> buttons_{};
    double elapsedSeconds_ = 0.0;
};

} // namespace derivean::application::ui
