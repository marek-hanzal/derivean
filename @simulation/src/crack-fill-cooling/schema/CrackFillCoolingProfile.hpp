#pragma once

namespace derivean::simulation::crackFillCooling {

struct CrackFillCoolingProfile {
    double solidusAboveWallKelvin;
    double liquidusAboveWallKelvin;
    double solidHeatCapacityJoulesPerKilogramKelvin;
    double mushyHeatCapacityJoulesPerKilogramKelvin;
    double conductanceWattsPerKilogramKelvin;
    double liquidusEnthalpyJoulesPerKilogram;
    double freezeSeconds;
};

} // namespace derivean::simulation::crackFillCooling
