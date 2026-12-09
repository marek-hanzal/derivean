#pragma once

namespace derivean::simulation::thermoelasticStrip {

struct ThermoelasticStripResponse {
    double freeMeanStrain = 0.0;
    double strainGradientPerMeter = 0.0;
    double freePeakTensionPascals = 0.0;
    double freeElasticEnergyJoulesPerSquareMeter = 0.0;
    double heldMeanTensionPascals = 0.0;
    double heldElasticEnergyJoulesPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::thermoelasticStrip
