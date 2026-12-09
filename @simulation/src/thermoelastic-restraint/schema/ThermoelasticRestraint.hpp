#pragma once

namespace derivean::simulation::thermoelasticRestraint {

struct ThermoelasticRestraint {
    double axialForceNewtonsPerMeter = 0.0;
    double extraElasticEnergyJoulesPerMeter = 0.0;
};

} // namespace derivean::simulation::thermoelasticRestraint
