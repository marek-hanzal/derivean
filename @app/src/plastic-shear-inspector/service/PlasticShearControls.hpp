#pragma once

#include "elastoplastic-shear/schema/ElastoplasticShearSample.hpp"
#include "elastoplastic-shear/schema/ElastoplasticShearState.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class PlasticShearControls final : public Rml::EventListener {
public:
    PlasticShearControls(Rml::ElementDocument& document,
        simulation::elastoplasticShear::ElastoplasticShearSample sample) noexcept;
    ~PlasticShearControls() override;

    PlasticShearControls(const PlasticShearControls&) = delete;
    PlasticShearControls& operator=(const PlasticShearControls&) = delete;

    bool attach();
    void ProcessEvent(Rml::Event& event) override;

private:
    bool show(simulation::elastoplasticShear::ElastoplasticShearState state);
    bool moveTo(double targetDisplacementMeters);

    Rml::ElementDocument& document_;
    const simulation::elastoplasticShear::ElastoplasticShearSample sample_;
    simulation::elastoplasticShear::ElastoplasticShearState state_{};
    std::array<Rml::Element*, 4> buttons_{};
    Rml::Element* specimen_ = nullptr;
    double yieldDisplacementMeters_ = 0.0;
};

} // namespace derivean::application::ui
