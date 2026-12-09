#pragma once

#include "post-impact-melt-transfer/schema/PostImpactMeltTransferTrial.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class PlanetMeltTransferControls final : public Rml::EventListener {
public:
    PlanetMeltTransferControls(Rml::ElementDocument& document, simulation::postImpact::PostImpactMeltTransferTrial& trial);
    ~PlanetMeltTransferControls() override;

    PlanetMeltTransferControls(const PlanetMeltTransferControls&) = delete;
    PlanetMeltTransferControls& operator=(const PlanetMeltTransferControls&) = delete;

    bool attach();
    bool reset(bool raised);
    bool advance(double seconds);
    void ProcessEvent(Rml::Event& event) override;

private:
    void publish();

    Rml::ElementDocument& document_;
    simulation::postImpact::PostImpactMeltTransferTrial& trial_;
    std::array<Rml::Element*, 3> buttons_{};
};

} // namespace derivean::application::ui
