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

// Computes hydrostatic Layer 1 thickness geopotential DeltaPhi_12 = R_d * T_1 * ln(1 + m_1 / m_2) [J/kg]
// between the surface and the Layer 1/2 interface (Suarez & Takacs 1995 §3.2 eqs. 16-17; Vallis 2017 §3.3).
float computeInterfaceGeopotentialThicknessGpu(
    float lowerMass,
    float upperMass,
    float specificGasConstant,
    float lowerTemperature
) {
    if (lowerMass <= 0.0 || upperMass <= 0.0 || specificGasConstant <= 0.0 || lowerTemperature <= 0.0) {
        return 0.0;
    }
    const float massRatio = (upperMass <= (1.0 / 15.0) * lowerMass) ? 15.0 : (lowerMass / upperMass);
    const float logOnePlusRatio = (massRatio < 0.05)
        ? (massRatio * (1.0 - massRatio * (0.5 - massRatio * ((1.0 / 3.0) - 0.25 * massRatio))))
        : log(1.0 + massRatio);
    return specificGasConstant * lowerTemperature * logOnePlusRatio;
}

// Computes hydrostatic geopotential offsets for one column:
//   x = surfaceGeopotential (Phi_s),
//   y = upperInterfaceGeopotential (Phi_s + DeltaPhi_12, transported with total Layer 2 mass flux to match interlayer work),
//   z = lowerPressureWork (R_d * T_1 * f(r), transported with advective Layer 1 mass flux),
//   w = upperPressureWork (R_d * T_2, transported with advective Layer 2 mass flux).
float4 computeTwoLayerGeopotentialOffsetsGpu(
    float surfaceGravity,
    float bedrockElevationMeters,
    float fluidDepthMeters,
    float lowerMass,
    float upperMass,
    float lowerBaroclinicWeight,
    float specificGasConstant,
    float lowerTemperature,
    float upperTemperature
) {
    const float2 surfaceGeopotentialDoubleSingle = computeSurfaceGeopotentialDoubleSingleGpu(
        surfaceGravity, bedrockElevationMeters, fluidDepthMeters
    );
    const float surfaceGeopotential = surfaceGeopotentialDoubleSingle.x + surfaceGeopotentialDoubleSingle.y;
    const float upperInterfaceGeopotential =
        surfaceGeopotential +
        computeInterfaceGeopotentialThicknessGpu(lowerMass, upperMass, specificGasConstant, lowerTemperature);
    const float lowerPressureWork = specificGasConstant * lowerTemperature * lowerBaroclinicWeight;
    const float upperPressureWork = specificGasConstant * upperTemperature;
    return float4(surfaceGeopotential, upperInterfaceGeopotential, lowerPressureWork, upperPressureWork);
}

// Antiderivative Psi(m_1, m_2) of min(ln(1 + m_1/m_2), ln(16)) w.r.t. m_2 matching
// computeInterfaceGeopotentialThicknessGpu identically (exact for m_1 / m_2 <= 15).
float computeSymmetricLayerPotentialIntegralGpu(float lowerMass, float upperMass) {
    if (lowerMass <= 0.0 || upperMass <= 0.0) {
        return 0.0;
    }
    const float kinkUpperMass = lowerMass * (1.0 / 15.0);
    if (upperMass <= kinkUpperMass) {
        return upperMass * log(16.0);
    }
    const float kinkIntegral = kinkUpperMass * log(16.0);
    const float kinkContinuousValue = kinkUpperMass * log(16.0) + lowerMass * log(1.0 + (1.0 / 15.0));
    const float lowerOverUpper = lowerMass / upperMass;
    const float upperOverLower = upperMass / lowerMass;
    const float logOnePlusLowerOverUpper = (lowerOverUpper < 0.05)
        ? (lowerOverUpper * (1.0 - lowerOverUpper * (0.5 - lowerOverUpper * ((1.0 / 3.0) - 0.25 * lowerOverUpper))))
        : log(1.0 + lowerOverUpper);
    const float logOnePlusUpperOverLower = (upperOverLower < 0.05)
        ? (upperOverLower * (1.0 - upperOverLower * (0.5 - upperOverLower * ((1.0 / 3.0) - 0.25 * upperOverLower))))
        : log(1.0 + upperOverLower);
    return (upperMass * logOnePlusLowerOverUpper + lowerMass * logOnePlusUpperOverLower) -
           (kinkContinuousValue - kinkIntegral);
}

// Applies exact zero-sum conservative hydrostatic interlayer pressure work W_{2->1} = integral(DeltaPhi_12 dm_2)
// between Layer 2 and Layer 1 in 48-bit double-single (Suarez & Takacs 1995 NASA TM-104606 Vol. 5 §2 eq. 9,
// §3.2 eqs. 16-17 & 23), closing dry adiabatic compression/expansion (c_p D(ln T)/Dt == R_d D(ln p)/Dt) while
// preserving 48-bit column total energy and thermal positivity above minimumAtmosphereTemperature.
void applyConservativeInterlayerPressureWorkGpu(
    float initialLowerMass,
    float initialUpperMass,
    float updatedLowerMass,
    float updatedUpperMass,
    float2 deltaUpperMassDoubleSingle,
    float initialLowerTemperature,
    float specificGasConstant,
    float specificHeatCapacity,
    float minimumAtmosphereTemperature,
    float maximumAtmosphereTemperature,
    float3 lowerMomentum,
    float3 upperMomentum,
    inout float2 lowerEnthalpyPlusKineticDoubleSingle,
    inout float2 upperEnthalpyPlusKineticDoubleSingle
) {
    if (initialLowerMass <= 1.0e-12 || updatedLowerMass <= 1.0e-12 || updatedUpperMass <= 1.0e-12 ||
        initialLowerTemperature <= 0.0 || specificGasConstant <= 0.0 || specificHeatCapacity <= 0.0 ||
        (deltaUpperMassDoubleSingle.x == 0.0 && deltaUpperMassDoubleSingle.y == 0.0)) {
        return;
    }

    const float deltaUpperMass = deltaUpperMassDoubleSingle.x + deltaUpperMassDoubleSingle.y;
    const float midpointLowerMass = 0.5 * (initialLowerMass + updatedLowerMass);
    const float minimumUpperMass = min(initialUpperMass, updatedUpperMass);
    float2 interlayerWorkDoubleSingle = float2(0.0, 0.0);
    if (minimumUpperMass > 0.0 && abs(deltaUpperMass) <= 0.05 * minimumUpperMass) {
        const float midpointUpperMass = 0.5 * (initialUpperMass + updatedUpperMass);
        const float interfaceThickness = computeInterfaceGeopotentialThicknessGpu(
            midpointLowerMass, midpointUpperMass, specificGasConstant, initialLowerTemperature
        );
        interlayerWorkDoubleSingle = multiplyDoubleSinglePairGpu(
            deltaUpperMassDoubleSingle,
            float2(interfaceThickness, 0.0)
        );
    } else {
        const float potentialDelta =
            computeSymmetricLayerPotentialIntegralGpu(midpointLowerMass, updatedUpperMass) -
            computeSymmetricLayerPotentialIntegralGpu(midpointLowerMass, initialUpperMass);
        interlayerWorkDoubleSingle = float2(specificGasConstant * initialLowerTemperature * potentialDelta, 0.0);
    }

    const float lowerKineticEnergy = 0.5 * dot(lowerMomentum, lowerMomentum) / updatedLowerMass;
    const float upperKineticEnergy = 0.5 * dot(upperMomentum, upperMomentum) / updatedUpperMass;
    const float lowerThermalEnthalpy = max(
        0.0, (lowerEnthalpyPlusKineticDoubleSingle.x + lowerEnthalpyPlusKineticDoubleSingle.y) - lowerKineticEnergy
    );
    const float upperThermalEnthalpy = max(
        0.0, (upperEnthalpyPlusKineticDoubleSingle.x + upperEnthalpyPlusKineticDoubleSingle.y) - upperKineticEnergy
    );
    const float lowerDropHeadroom = max(0.0, lowerThermalEnthalpy - updatedLowerMass * specificHeatCapacity * minimumAtmosphereTemperature);
    const float upperDropHeadroom = max(0.0, upperThermalEnthalpy - updatedUpperMass * specificHeatCapacity * minimumAtmosphereTemperature);
    const float lowerGainHeadroom = max(0.0, updatedLowerMass * specificHeatCapacity * maximumAtmosphereTemperature - lowerThermalEnthalpy);
    const float upperGainHeadroom = max(0.0, updatedUpperMass * specificHeatCapacity * maximumAtmosphereTemperature - upperThermalEnthalpy);
    const float maximumPositiveWork = min(upperDropHeadroom, lowerGainHeadroom);
    const float maximumNegativeWork = min(lowerDropHeadroom, upperGainHeadroom);
    const float estimatedWork = interlayerWorkDoubleSingle.x + interlayerWorkDoubleSingle.y;
    if (estimatedWork > maximumPositiveWork) {
        interlayerWorkDoubleSingle = float2(maximumPositiveWork, 0.0);
    } else if (estimatedWork < -maximumNegativeWork) {
        interlayerWorkDoubleSingle = float2(-maximumNegativeWork, 0.0);
    }

    lowerEnthalpyPlusKineticDoubleSingle = addDoubleSinglePairGpu(
        lowerEnthalpyPlusKineticDoubleSingle,
        interlayerWorkDoubleSingle
    );
    upperEnthalpyPlusKineticDoubleSingle = subtractDoubleSinglePairGpu(
        upperEnthalpyPlusKineticDoubleSingle,
        interlayerWorkDoubleSingle
    );
}
