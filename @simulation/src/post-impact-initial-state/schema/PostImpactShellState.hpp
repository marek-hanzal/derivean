#pragma once

namespace derivean::simulation::postImpact {

struct PostImpactShellState {
    double temperatureKelvin;
    double pressurePascals;
    double densityKilogramsPerCubicMeter;
    double metallicIronMassFraction;
    double liquidVolumeFraction;
};

} // namespace derivean::simulation::postImpact
