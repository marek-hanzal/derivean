#pragma once

#include "post-impact-covered-melt/schema/PostImpactCoveredMeltFlow.hpp"

#include <RmlUi/Core/EventListener.h>
#include <optional>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class PlanetCoveredMeltControls final : public Rml::EventListener {
public:
    PlanetCoveredMeltControls(Rml::ElementDocument& document, std::optional<simulation::postImpact::PostImpactCoveredMeltFlow>& flow);
    ~PlanetCoveredMeltControls() override;

    PlanetCoveredMeltControls(const PlanetCoveredMeltControls&) = delete;
    PlanetCoveredMeltControls& operator=(const PlanetCoveredMeltControls&) = delete;

    bool attach();
    void setLayer(std::optional<simulation::postImpact::PostImpactCoveredMeltLayer> layer);
    bool reset(double preparedFirstCellMassFraction);
    bool advance(double seconds);
    void ProcessEvent(Rml::Event& event) override;

private:
    void publish();

    Rml::ElementDocument& document_;
    std::optional<simulation::postImpact::PostImpactCoveredMeltFlow>& flow_;
    std::optional<simulation::postImpact::PostImpactCoveredMeltLayer> layer_;
    std::array<Rml::Element*, 3> buttons_{};
};

} // namespace derivean::application::ui
