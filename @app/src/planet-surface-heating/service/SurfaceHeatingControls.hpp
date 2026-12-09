#pragma once

#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"

#include <RmlUi/Core/EventListener.h>
#include <optional>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class SurfaceHeatingControls final : public Rml::EventListener {
public:
    ~SurfaceHeatingControls() override;
    bool attach(Rml::ElementDocument& document);
    void ProcessEvent(Rml::Event& event) override;
    [[nodiscard]] std::optional<simulation::postImpact::MantleConvection> takeSelection() noexcept;

private:
    Rml::Element* sameSupply_ = nullptr;
    Rml::Element* centerConduction_ = nullptr;
    std::optional<simulation::postImpact::MantleConvection> selection_;
};

} // namespace derivean::application::ui
