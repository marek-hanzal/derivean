#pragma once

#include "inclined-shear-release/schema/InclinedShearConfiguration.hpp"
#include "inclined-shear-release/schema/InclinedShearResponse.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class InclinedShearControls final : public Rml::EventListener {
public:
    InclinedShearControls(Rml::ElementDocument& document, simulation::elastoplasticShear::ElastoplasticShearSample layer,
        double gravityMetersPerSecondSquared) noexcept;
    ~InclinedShearControls() override;

    InclinedShearControls(const InclinedShearControls&) = delete;
    InclinedShearControls& operator=(const InclinedShearControls&) = delete;

    bool attach();
    void ProcessEvent(Rml::Event& event) override;

private:
    bool prepare(bool heavyLoad);
    bool release();
    bool catchAndUnload();
    bool show(simulation::inclinedShearRelease::InclinedShearResponse response);

    Rml::ElementDocument& document_;
    simulation::inclinedShearRelease::InclinedShearConfiguration configuration_;
    simulation::inclinedShearRelease::InclinedShearResponse response_{};
    std::array<Rml::Element*, 5> buttons_{};
    Rml::Element* specimen_ = nullptr;
    bool heavyLoad_ = false;
};

} // namespace derivean::application::ui
