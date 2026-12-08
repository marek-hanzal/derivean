#pragma once

// Keep the four 16-byte rows in sync with @render/src/planet/type/PlanetAtmosphereUniforms.hpp.
struct PlanetAtmosphereUniforms {
    // x = atmosphereEnabledFlag, y = specificHeatCapacityJoulesPerKilogramKelvin,
    // z = specificGasConstantJoulesPerKilogramKelvin, w = poissonExponent
    float4 atmosphereFlagsAndThermodynamics;
    // x = longwaveMassAbsorptionCoefficient [m^2/kg] (includes diffusivity factor),
    // y = shortwaveMassAbsorptionCoefficient [m^2/kg],
    // z = sensibleHeatTransferCoefficient, w = minimumSurfaceWindSpeedMetersPerSecond [m/s]
    float4 atmosphereOpticalParameters;
    // x = dryConvectiveAdjustmentEnabledFlag, y = convectiveAdjustmentTimescaleSeconds [s],
    // z = minimumAtmosphereTemperatureKelvin [K], w = maximumAtmosphereTemperatureKelvin [K]
    float4 atmosphereConvectionAndBounds;
    // x = surfaceGravityMetersPerSecondSquared [m/s^2], yzw = reserved
    float4 atmosphereGravityAndReserved;
};
