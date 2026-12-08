#pragma once

// Keep the eight 16-byte rows in sync with @engine/src/gpu/type/GpuPlanetAtmosphereCellState.hpp.
struct PlanetAtmosphereCellState {
    // x = lowerMassHigh, y = lowerMassLow, z = upperMassHigh, w = upperMassLow [kg/m^2]
    float4 layerColumnMassDoubleSingle;
    // xyz = lowerLayerMomentum [kg/(m*s)], w = lowerLayerTemperatureKelvin [K]
    float4 lowerLayerMomentumAndTemperature;
    // xyz = upperLayerMomentum [kg/(m*s)], w = upperLayerTemperatureKelvin [K]
    float4 upperLayerMomentumAndTemperature;
    // x = lowerEnthalpyHigh, y = lowerEnthalpyLow, z = upperEnthalpyHigh, w = upperEnthalpyLow [J/m^2]
    float4 layerEnthalpyDoubleSingle;
    // x = radiatedHigh, y = radiatedLow, z = absorbedSolarHigh, w = absorbedSolarLow [J/m^2]
    float4 cumulativeTopOfAtmosphereRadiativeLedger;
    // x = pendingOutgassingMass [kg/m^2], y = pendingOutgassingEnthalpy [J/m^2],
    // z = topOfAtmosphereOutgoingLongwaveFlux [W/m^2], w = surfaceSensibleHeatFlux [W/m^2]
    float4 outgassingSourceAndInstantaneousFluxes;
    // x = outgassedMassHigh, y = outgassedMassLow, z = outgassedEnthalpyHigh, w = outgassedEnthalpyLow
    float4 cumulativeOutgassedLedger;
    // x = surfaceGeopotentialWorkHigh, y = surfaceGeopotentialWorkLow,
    // z = outgassedSurfaceGeopotentialHigh, w = outgassedSurfaceGeopotentialLow [J/m^2]
    float4 cumulativeSurfaceAndOutgassedGeopotentialLedger;
};
