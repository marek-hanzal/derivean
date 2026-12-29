#pragma once

namespace derivean::simulation::columnThermal {

struct ImplicitTwoNodeResult {
    double mantleEnergyJoules = 0.0;
    double mantleTemperatureKelvin = 0.0;
    double crustEnergyJoules = 0.0;
    double crustTemperatureKelvin = 0.0;
    double liquidFraction = 0.0;
    double skinTemperatureKelvin = 0.0;
    double radiatedEnergyJoules = 0.0;
    double solarEnergyJoules = 0.0;
    double lateralHeatEnergyJoules = 0.0;
    double coreHeatExtractedJoules = 0.0;
    double mantleToCrustEnergyJoules = 0.0;
    double endMeltMobility = 0.0;
    double endMantleLiquidFraction = 0.0;
    double endMantleMobility = 0.0;
};

} // namespace derivean::simulation::columnThermal
