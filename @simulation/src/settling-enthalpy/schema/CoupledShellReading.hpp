#pragma once

namespace derivean::simulation::settlingEnthalpy {

struct CoupledShellReading {
    double innerRadiusMeters;
    double outerRadiusMeters;
    double dispersedMassKilograms;
    double carrierMassKilograms;
    double temperatureKelvin;
    double dispersedMeltFraction;
    double carrierMeltFraction;
    double thermalEnthalpyJoules;
    double depositedHeatJoules;
};

} // namespace derivean::simulation::settlingEnthalpy
