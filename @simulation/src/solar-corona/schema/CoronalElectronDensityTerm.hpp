#pragma once

namespace derivean::simulation::astronomy {

struct CoronalElectronDensityTerm {
    double equatorialElectronsPerCubicMeter;
    double inverseRadiusExponent;
    double latitudeReduction;
    double latitudeSineExponent;
};

} // namespace derivean::simulation::astronomy
