#pragma once

#include "material/type/MaterialIdentifier.hpp"

#include <optional>

namespace derivean::simulation::planet {

struct PlanetContinuousSample {
    material::MaterialIdentifier materialIdentifier = material::MaterialIdentifier::Air;
    double fluidDepthMeters = 0.0;
    double bedrockElevationMeters = 0.0;
    double surfaceElevationOffsetMeters = 0.0;
    double temperatureKelvin = 0.0;
    double specificEnthalpyEquivalentKelvin = 0.0;
    double columnEnthalpyEquivalentKelvinMeters = 0.0;
    double solidFraction = 0.0;
    double flowEastMetersPerSecond = 0.0;
    double flowNorthMetersPerSecond = 0.0;
    double flowSpeedMetersPerSecond = 0.0;
    std::optional<double> depthRateMetersPerSecond;
    std::optional<double> temperatureRateKelvinPerSecond;
    double mantleTemperatureDeltaKelvin = 0.0;
    double crustThicknessMeters = 0.0;
    double chemicalCrustThicknessMeters = 0.0;
    double crustFelsicFraction = 0.0;
    double lithosphereThicknessMeters = 0.0;
    double crustAgeSeconds = 0.0;
};

} // namespace derivean::simulation::planet
