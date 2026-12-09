#include "viscous-momentum-inspector/service/ViscousMomentumControls.hpp"

#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "viscous-momentum-exchange/fn/AdvanceViscousMomentum.hpp"
#include "viscous-momentum-inspector/constant/ViscousMomentumFixture.hpp"
#include "viscous-momentum-inspector/fn/PublishViscousMomentumReadings.hpp"

#include <RmlUi/Core/Event.h>
#include <cmath>

namespace derivean::application::ui {

namespace {

constexpr const char* buttonIdentifiers[] = {"reset-momentum", "advance-momentum-one-interval", "advance-momentum-three-intervals"};
constexpr double buttonRelaxationIntervals[] = {0.0, 1.0, 3.0};

} // namespace

ViscousMomentumControls::ViscousMomentumControls(Rml::ElementDocument& document) noexcept
    : document_(document), state_(momentumFixtureInitialState) {}

ViscousMomentumControls::~ViscousMomentumControls() {
    for (auto* button : buttons_) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool ViscousMomentumControls::attach() {
    const auto relaxation = simulation::viscousMomentumExchange::computeViscousMomentumRelaxationSeconds(momentumFixtureFace);
    if (!relaxation || !std::isfinite(*relaxation)) {
        return false;
    }
    relaxationSeconds_ = *relaxation;
    for (std::size_t index = 0; index < buttons_.size(); ++index) {
        auto* button = document_.GetElementById(buttonIdentifiers[index]);
        if (button == nullptr) {
            return false;
        }
        buttons_[index] = button;
        button->AddEventListener(Rml::EventId::Click, this);
        if (buttonRelaxationIntervals[index] > 0.0) {
            setDocumentElementNumber(document_, buttonIdentifiers[index], "+%.1f µs",
                buttonRelaxationIntervals[index] * relaxationSeconds_ * 1e6);
        }
    }
    setDocumentElementNumber(document_, "fluid-slab-mass", "%.2f g", momentumSlabMassKilograms * 1000.0);
    setDocumentElementNumber(document_, "fluid-center-spacing", "%.2f mm", momentumFixtureFace.centroidSeparationMeters * 1000.0);
    setDocumentElementNumber(document_, "fluid-dynamic-viscosity", "%.1f Pa·s", momentumFixtureFace.dynamicViscosityPascalSeconds);
    publishViscousMomentumReadings(document_, state_, elapsedSeconds_);
    return true;
}

void ViscousMomentumControls::ProcessEvent(Rml::Event& event) {
    for (std::size_t index = 0; index < buttons_.size(); ++index) {
        if (event.GetCurrentElement() != buttons_[index]) {
            continue;
        }
        const double stepSeconds = buttonRelaxationIntervals[index] * relaxationSeconds_;
        if (stepSeconds == 0.0) {
            state_ = momentumFixtureInitialState;
            elapsedSeconds_ = 0.0;
        } else {
            const auto next = simulation::viscousMomentumExchange::advanceViscousMomentum(momentumFixtureFace, state_, stepSeconds);
            if (!next) {
                setDocumentElementText(document_, "momentum-step-status", "Step failed");
                return;
            }
            state_ = *next;
            elapsedSeconds_ += stepSeconds;
        }
        setDocumentElementText(document_, "momentum-step-status", "");
        publishViscousMomentumReadings(document_, state_, elapsedSeconds_);
        return;
    }
}

} // namespace derivean::application::ui
