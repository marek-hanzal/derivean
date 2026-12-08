#pragma once

// Keep the four 16-byte rows in sync with @engine/src/gpu/type/GpuPlanetAtmosphereEdgeFlux.hpp.
struct PlanetAtmosphereEdgeFlux {
    // x = massFlux [kg/s], y = totalEnergyFlux [W],
    // z = netNormalMomentumFluxFirst [N], w = netNormalMomentumFluxSecond [N]
    float4 lowerScalarAndNormalFluxes;
    // xyz = upwind tangential momentum flux [N], w = reserved
    float4 lowerTangentialMomentumFlux;
    // x = massFlux [kg/s], y = totalEnergyFlux [W],
    // z = netNormalMomentumFluxFirst [N], w = netNormalMomentumFluxSecond [N]
    float4 upperScalarAndNormalFluxes;
    // xyz = upwind tangential momentum flux [N], w = reserved
    float4 upperTangentialMomentumFlux;
};
