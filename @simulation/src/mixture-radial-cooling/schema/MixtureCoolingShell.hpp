#pragma once

#include "mixture-cooling/schema/MixtureConstituent.hpp"
#include "mixture-cooling/schema/MixtureEquilibrium.hpp"
#include "mixture-radial-cooling/schema/LiquidEquilibriumReference.hpp"

#include <array>

namespace derivean::simulation::mixtureRadialCooling {

struct MixtureCoolingShell {
    double midpointDepthMeters;
    double initialEnthalpyJoulesPerSquareMeter;
    std::array<mixtureCooling::MixtureConstituent, 2> constituentsPerSquareMeter;
    double inwardConductanceWattsPerSquareMeterKelvin = 0.0;
    double enthalpyChangeJoulesPerSquareMeter = 0.0;
    mixtureCooling::MixtureEquilibrium equilibrium;
    double inwardBoundaryDepthMeters = 0.0;
    double volumePerSquareMeter = 0.0;
    double inwardConvectiveConductanceWattsPerSquareMeterKelvin = 0.0;
    double inwardAdiabaticTemperatureRiseRatio = 0.0;
    double inwardFaceSpacingMeters = 0.0;
    double inwardThermalExpansionTimesGravity = 0.0;
    double inwardConvectionFluxPerDiffusivity = 0.0;
    LiquidEquilibriumReference liquidEquilibriumReference{};
};

} // namespace derivean::simulation::mixtureRadialCooling
