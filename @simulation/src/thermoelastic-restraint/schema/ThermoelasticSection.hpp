#pragma once

namespace derivean::simulation::thermoelasticRestraint {

struct ThermoelasticSection {
    double thicknessMeters = 0.0;
    double freeMeanStrain = 0.0;
    double freePeakTensionPascals = 0.0;
};

} // namespace derivean::simulation::thermoelasticRestraint
