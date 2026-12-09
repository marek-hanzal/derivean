#pragma once

#include "viscous-momentum-exchange/schema/ViscousMomentumState.hpp"

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

void publishViscousMomentumReadings(Rml::ElementDocument& document,
    simulation::viscousMomentumExchange::ViscousMomentumState state, double elapsedSeconds);

} // namespace derivean::application::ui
