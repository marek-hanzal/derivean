#pragma once

#include "viscous-momentum-exchange/schema/ViscousMomentumState.hpp"

namespace derivean::simulation::viscousShearTravel {

struct ViscousShearTravel {
    viscousMomentumExchange::ViscousMomentumState momentum;
    double firstDisplacementMeters;
    double secondDisplacementMeters;
};

} // namespace derivean::simulation::viscousShearTravel
