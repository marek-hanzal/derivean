#pragma once

#include "simulation/atmosphere/AtmosphereDoubleSingleMath.slang"
#include "simulation/atmosphere/PlanetAtmosphereCellState.slang"

// Computes exact 48-bit surface geopotential Phi_surface = g * (bedrockElevation + max(fluidDepth, 0)) [J/kg]
// for hydrostatic total-energy conservation over variable topography (Suarez & Takacs 1995 §3.2 eq. 23;
// Berrisford et al. 2011 §4.4 eq. 9).
float2 computeSurfaceGeopotentialDoubleSingleGpu(
    float surfaceGravityMetersPerSecondSquared,
    float bedrockElevationMeters,
    float fluidDepthMeters
) {
    if (surfaceGravityMetersPerSecondSquared <= 0.0) {
        return float2(0.0, 0.0);
    }
    const float2 surfaceElevationDoubleSingle = addDoubleSinglePairGpu(
        float2(bedrockElevationMeters, 0.0),
        float2(max(fluidDepthMeters, 0.0), 0.0)
    );
    return multiplyDoubleSinglePairGpu(
        float2(surfaceGravityMetersPerSecondSquared, 0.0),
        surfaceElevationDoubleSingle
    );
}

// Records exact 48-bit surface geopotential energy [J/m^2] carried by mass outgassed at surface elevation z_s.
void recordAtmosphereOutgassedSurfaceGeopotentialGpu(
    inout PlanetAtmosphereCellState atmosphereState,
    float pendingOutgassingMassKilogramsPerSquareMeter,
    float2 surfaceGeopotentialDoubleSingle
) {
    if (pendingOutgassingMassKilogramsPerSquareMeter <= 0.0) {
        return;
    }
    const float2 injectedGeopotentialDoubleSingle = multiplyDoubleSinglePairGpu(
        float2(pendingOutgassingMassKilogramsPerSquareMeter, 0.0),
        surfaceGeopotentialDoubleSingle
    );
    atmosphereState.cumulativeSurfaceAndOutgassedGeopotentialLedger.zw = addDoubleSinglePairGpu(
        atmosphereState.cumulativeSurfaceAndOutgassedGeopotentialLedger.zw,
        injectedGeopotentialDoubleSingle
    );
}

// Records exact 48-bit mechanical lifting/subsidence boundary work (m_1 + m_2) * g * Delta(b + h) [J/m^2]
// whenever tectonic isostasy or surface fluid depth moves beneath an active atmosphere.
// Strictly a no-op (zero bytes modified) on stationary topography or in vacuum.
void recordAtmosphereSurfaceBoundaryWorkGpu(
    inout PlanetAtmosphereCellState atmosphereState,
    float surfaceGravityMetersPerSecondSquared,
    float previousBedrockElevationMeters,
    float previousFluidDepthMeters,
    float updatedBedrockElevationMeters,
    float updatedFluidDepthMeters
) {
    if (surfaceGravityMetersPerSecondSquared <= 0.0) {
        return;
    }
    const float2 totalMassDoubleSingle = addDoubleSinglePairGpu(
        atmosphereState.layerColumnMassDoubleSingle.xy,
        atmosphereState.layerColumnMassDoubleSingle.zw
    );
    if (totalMassDoubleSingle.x + totalMassDoubleSingle.y <= 0.0) {
        return;
    }
    const float2 previousElevationDoubleSingle = addDoubleSinglePairGpu(
        float2(previousBedrockElevationMeters, 0.0),
        float2(max(previousFluidDepthMeters, 0.0), 0.0)
    );
    const float2 updatedElevationDoubleSingle = addDoubleSinglePairGpu(
        float2(updatedBedrockElevationMeters, 0.0),
        float2(max(updatedFluidDepthMeters, 0.0), 0.0)
    );
    const float2 deltaElevationDoubleSingle = subtractDoubleSinglePairGpu(
        updatedElevationDoubleSingle,
        previousElevationDoubleSingle
    );
    if (deltaElevationDoubleSingle.x == 0.0 && deltaElevationDoubleSingle.y == 0.0) {
        return;
    }
    const float2 deltaGeopotentialDoubleSingle = multiplyDoubleSinglePairGpu(
        float2(surfaceGravityMetersPerSecondSquared, 0.0),
        deltaElevationDoubleSingle
    );
    const float2 boundaryWorkDoubleSingle = multiplyDoubleSinglePairGpu(
        totalMassDoubleSingle,
        deltaGeopotentialDoubleSingle
    );
    atmosphereState.cumulativeSurfaceAndOutgassedGeopotentialLedger.xy = addDoubleSinglePairGpu(
        atmosphereState.cumulativeSurfaceAndOutgassedGeopotentialLedger.xy,
        boundaryWorkDoubleSingle
    );
}
