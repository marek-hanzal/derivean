#pragma once

#include "viscous-momentum-exchange/schema/ViscousMomentumState.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class ViscousMomentumControls final : public Rml::EventListener {
public:
    explicit ViscousMomentumControls(Rml::ElementDocument& document) noexcept;
    ~ViscousMomentumControls() override;

    ViscousMomentumControls(const ViscousMomentumControls&) = delete;
    ViscousMomentumControls& operator=(const ViscousMomentumControls&) = delete;

    bool attach();
    void ProcessEvent(Rml::Event& event) override;

private:
    Rml::ElementDocument& document_;
    std::array<Rml::Element*, 3> buttons_{};
    simulation::viscousMomentumExchange::ViscousMomentumState state_;
    double elapsedSeconds_ = 0.0;
    double relaxationSeconds_ = 0.0;
};

} // namespace derivean::application::ui
