#pragma once

#include "simulation/DoubleSingleCommon.slang"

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

void canonicalizePlanetAtmosphereCellStateGpu(inout PlanetAtmosphereCellState atmosphereState) {
    atmosphereState.layerColumnMassDoubleSingle = float4(
        canonicalizeDoubleSingleForDoubleRoundTripGpu(atmosphereState.layerColumnMassDoubleSingle.xy),
        canonicalizeDoubleSingleForDoubleRoundTripGpu(atmosphereState.layerColumnMassDoubleSingle.zw)
    );
    atmosphereState.layerEnthalpyDoubleSingle = float4(
        canonicalizeDoubleSingleForDoubleRoundTripGpu(atmosphereState.layerEnthalpyDoubleSingle.xy),
        canonicalizeDoubleSingleForDoubleRoundTripGpu(atmosphereState.layerEnthalpyDoubleSingle.zw)
    );
    atmosphereState.cumulativeTopOfAtmosphereRadiativeLedger = float4(
        canonicalizeDoubleSingleForDoubleRoundTripGpu(atmosphereState.cumulativeTopOfAtmosphereRadiativeLedger.xy),
        canonicalizeDoubleSingleForDoubleRoundTripGpu(atmosphereState.cumulativeTopOfAtmosphereRadiativeLedger.zw)
    );
    atmosphereState.outgassingSourceAndInstantaneousFluxes = float4(
        (atmosphereState.outgassingSourceAndInstantaneousFluxes.x == 0.0) ? 0.0 : atmosphereState.outgassingSourceAndInstantaneousFluxes.x,
        (atmosphereState.outgassingSourceAndInstantaneousFluxes.y == 0.0) ? 0.0 : atmosphereState.outgassingSourceAndInstantaneousFluxes.y,
        (atmosphereState.outgassingSourceAndInstantaneousFluxes.z == 0.0) ? 0.0 : atmosphereState.outgassingSourceAndInstantaneousFluxes.z,
        (atmosphereState.outgassingSourceAndInstantaneousFluxes.w == 0.0) ? 0.0 : atmosphereState.outgassingSourceAndInstantaneousFluxes.w
    );
    atmosphereState.cumulativeOutgassedLedger = float4(
        canonicalizeDoubleSingleForDoubleRoundTripGpu(atmosphereState.cumulativeOutgassedLedger.xy),
        canonicalizeDoubleSingleForDoubleRoundTripGpu(atmosphereState.cumulativeOutgassedLedger.zw)
    );
    atmosphereState.cumulativeSurfaceAndOutgassedGeopotentialLedger = float4(
        canonicalizeDoubleSingleForDoubleRoundTripGpu(atmosphereState.cumulativeSurfaceAndOutgassedGeopotentialLedger.xy),
        canonicalizeDoubleSingleForDoubleRoundTripGpu(atmosphereState.cumulativeSurfaceAndOutgassedGeopotentialLedger.zw)
    );
}
