#pragma once

#include "simulation/atmosphere/AtmosphereDoubleSingleMath.slang"

// Vertical mass-weighted log-pressure factor f(r) = 1 - ln(1 + r) / r for Layer 1 baroclinic PGF.
float computeLowerLayerBaroclinicWeightGpu(float lowerMass, float upperMass) {
    if (lowerMass <= 0.0) {
        return 0.0;
    }
    if (upperMass <= 0.0) {
        return 1.0;
    }
    const float massRatio = lowerMass / upperMass;
    if (massRatio < 0.05) {
        return massRatio * (0.5 - massRatio * ((1.0 / 3.0) - massRatio * (0.25 - massRatio * 0.2)));
    }
    return clamp(1.0 - log(1.0 + massRatio) / massRatio, 0.0, 1.0);
}

// Reconstructs 48-bit Audusse-style hydrostatic interface weights w_c = exp(-max(0, +-deltaPhi) / (R_d * T_e))
// so an isothermal resting atmosphere over 0..8,000 m topography cancels to double-single precision.
void computeWellBalancedInterfaceWeightsGpu(
    float2 geopotentialDifferenceDoubleSingle,
    float specificGasConstantJoulesPerKilogramKelvin,
    float2 edgeTemperatureDoubleSingle,
    out float2 firstWeightDoubleSingleOut,
    out float2 secondWeightDoubleSingleOut
) {
    firstWeightDoubleSingleOut = float2(1.0, 0.0);
    secondWeightDoubleSingleOut = float2(1.0, 0.0);
    const float gasTimesTemperatureEstimate =
        specificGasConstantJoulesPerKilogramKelvin * (edgeTemperatureDoubleSingle.x + edgeTemperatureDoubleSingle.y);
    if (gasTimesTemperatureEstimate <= 0.0) {
        return;
    }
    const float geopotentialDifferenceEstimate =
        geopotentialDifferenceDoubleSingle.x + geopotentialDifferenceDoubleSingle.y;
    if (geopotentialDifferenceEstimate == 0.0) {
        return;
    }
    const float2 gasTimesTemperatureDoubleSingle = multiplyDoubleSinglePairGpu(
        float2(specificGasConstantJoulesPerKilogramKelvin, 0.0),
        edgeTemperatureDoubleSingle
    );
    const float2 exponentRatio = divideDoubleSinglePairGpu(
        geopotentialDifferenceDoubleSingle,
        gasTimesTemperatureDoubleSingle
    );
    if (geopotentialDifferenceEstimate > 0.0) {
        firstWeightDoubleSingleOut = exponentialDoubleSingleGpu(float2(-exponentRatio.x, -exponentRatio.y));
    } else {
        secondWeightDoubleSingleOut = exponentialDoubleSingleGpu(exponentRatio);
    }
}

struct AtmosphereLayerEdgeFluxInputGpu {
    float edgeLengthMeters;
    float substepDeltaSeconds;
    float maximumEdgeOutflowDonorFraction;
    float minimumRegularizationColumnMass;
    float firstCellAreaSquareMeters;
    float secondCellAreaSquareMeters;
    float firstMass;
    float secondMass;
    float firstReconstructedMass;
    float secondReconstructedMass;
    float reconstructedMassDifference;
    float firstTotalSpecificEnergy;
    float secondTotalSpecificEnergy;
    float3 firstVelocity;
    float3 secondVelocity;
    float3 outwardFirstTangent;
    float3 outwardSecondTangent;
    float firstAcousticSpeed;
    float secondAcousticSpeed;
    float edgePressureJumpNewtonsPerMeter;
};

// Computes positivity-preserving Local Lax-Friedrichs (Rusanov) mass, total energy, net normal momentum,
// and upwind tangential momentum fluxes for one atmospheric layer across an undirected SCVT edge.
void computeAtmosphereLayerRusanovEdgeFluxGpu(
    AtmosphereLayerEdgeFluxInputGpu input,
    out float4 scalarAndNormalFluxesOut,
    out float4 tangentialMomentumFluxOut
) {
    if (input.firstMass <= 0.0 && input.secondMass <= 0.0) {
        scalarAndNormalFluxesOut = float4(0.0, 0.0, 0.0, 0.0);
        tangentialMomentumFluxOut = float4(0.0, 0.0, 0.0, 0.0);
        return;
    }

    const float firstNormalVelocity = dot(input.firstVelocity, input.outwardFirstTangent);
    const float secondNormalVelocity = -dot(input.secondVelocity, input.outwardSecondTangent);
    const float rusanovWaveSpeed = max(
        abs(firstNormalVelocity) + input.firstAcousticSpeed,
        abs(secondNormalVelocity) + input.secondAcousticSpeed
    );

    const float firstNormalMassFlux = input.firstReconstructedMass * firstNormalVelocity;
    const float secondNormalMassFlux = input.secondReconstructedMass * secondNormalVelocity;
    const float rawMassFlux = input.edgeLengthMeters * (
        0.5 * (firstNormalMassFlux + secondNormalMassFlux) -
        0.5 * rusanovWaveSpeed * input.reconstructedMassDifference
    );

    const bool flowFirstToSecond = (rawMassFlux >= 0.0);
    const float donorArea = flowFirstToSecond ? input.firstCellAreaSquareMeters : input.secondCellAreaSquareMeters;
    const float donorMass = flowFirstToSecond ? input.firstMass : input.secondMass;
    const float maximumOutflowFlux = (input.substepDeltaSeconds > 0.0)
        ? (input.maximumEdgeOutflowDonorFraction * donorArea * donorMass / input.substepDeltaSeconds)
        : 0.0;
    const float cappedMassFlux = clamp(rawMassFlux, -maximumOutflowFlux, maximumOutflowFlux);

    const float upwindSpecificTotalEnergy =
        flowFirstToSecond ? input.firstTotalSpecificEnergy : input.secondTotalSpecificEnergy;
    const float totalEnergyFlux = cappedMassFlux * upwindSpecificTotalEnergy;

    const float advectiveNormalMomentumFlux =
        0.5 * (firstNormalMassFlux * firstNormalVelocity + secondNormalMassFlux * secondNormalVelocity) -
        0.5 * rusanovWaveSpeed * (secondNormalMassFlux - firstNormalMassFlux);
    const float netNormalMomentumFirst =
        input.edgeLengthMeters * (advectiveNormalMomentumFlux + 0.5 * input.edgePressureJumpNewtonsPerMeter);
    const float netNormalMomentumSecond =
        input.edgeLengthMeters * (advectiveNormalMomentumFlux - 0.5 * input.edgePressureJumpNewtonsPerMeter);

    const float3 upwindTangentialVelocity = flowFirstToSecond
        ? (input.firstVelocity - input.outwardFirstTangent * firstNormalVelocity)
        : (input.secondVelocity + input.outwardSecondTangent * secondNormalVelocity);

    scalarAndNormalFluxesOut = float4(
        cappedMassFlux,
        totalEnergyFlux,
        netNormalMomentumFirst,
        netNormalMomentumSecond
    );
    tangentialMomentumFluxOut = float4(upwindTangentialVelocity * cappedMassFlux, 0.0);
}

// Factored 48-bit interface geopotential difference deltaPhi_12 so identical (r_L == r_R, T1_L == T1_R)
// reduces exactly to deltaPhi_s without log cancellation across neighboring elevated columns.
float2 computeInterfaceGeopotentialDifferenceDoubleSingleGpu(
    float2 surfaceGeopotentialDifferenceDoubleSingle,
    float2 firstLowerMassDoubleSingle,
    float2 firstUpperMassDoubleSingle,
    float2 secondLowerMassDoubleSingle,
    float2 secondUpperMassDoubleSingle,
    float2 edgeLowerTemperatureDoubleSingle,
    float2 lowerTemperatureDifferenceDoubleSingle,
    float specificGasConstantJoulesPerKilogramKelvin
) {
    const float firstUpperMass = max(0.0, firstUpperMassDoubleSingle.x + firstUpperMassDoubleSingle.y);
    const float secondUpperMass = max(0.0, secondUpperMassDoubleSingle.x + secondUpperMassDoubleSingle.y);
    if (firstUpperMass <= 0.0 || secondUpperMass <= 0.0) {
        return surfaceGeopotentialDifferenceDoubleSingle;
    }
    const float2 firstMassRatioDoubleSingle = divideDoubleSinglePairGpu(firstLowerMassDoubleSingle, firstUpperMassDoubleSingle);
    const float2 secondMassRatioDoubleSingle = divideDoubleSinglePairGpu(secondLowerMassDoubleSingle, secondUpperMassDoubleSingle);
    const float2 ratioDifferenceDoubleSingle = subtractDoubleSinglePairGpu(secondMassRatioDoubleSingle, firstMassRatioDoubleSingle);
    const float2 onePlusFirstRatio = addDoubleSinglePairGpu(float2(1.0, 0.0), firstMassRatioDoubleSingle);
    const float2 onePlusSecondRatio = addDoubleSinglePairGpu(float2(1.0, 0.0), secondMassRatioDoubleSingle);
    const float2 logRatioDifference = naturalLogarithmDoubleSingleGpu(
        addDoubleSinglePairGpu(float2(1.0, 0.0), divideDoubleSinglePairGpu(ratioDifferenceDoubleSingle, onePlusFirstRatio))
    );
    const float2 meanLogThicknessFactor = scaleDoubleSingleByPowerOfTwoGpu(
        addDoubleSinglePairGpu(naturalLogarithmDoubleSingleGpu(onePlusFirstRatio), naturalLogarithmDoubleSingleGpu(onePlusSecondRatio)),
        -1
    );
    const float2 thicknessJumpDoubleSingle = multiplyDoubleSinglePairGpu(
        float2(specificGasConstantJoulesPerKilogramKelvin, 0.0),
        addDoubleSinglePairGpu(
            multiplyDoubleSinglePairGpu(edgeLowerTemperatureDoubleSingle, logRatioDifference),
            multiplyDoubleSinglePairGpu(lowerTemperatureDifferenceDoubleSingle, meanLogThicknessFactor)
        )
    );
    return addDoubleSinglePairGpu(surfaceGeopotentialDifferenceDoubleSingle, thicknessJumpDoubleSingle);
}

float2 deriveLayerTemperatureDoubleSingleGpu(
    float layerMass,
    float2 layerMassDoubleSingle,
    float2 layerEnthalpyDoubleSingle,
    float2 specificHeatDoubleSingle
) {
    if (layerMass <= 0.0 || specificHeatDoubleSingle.x <= 0.0) {
        return float2(0.0, 0.0);
    }
    return divideDoubleSinglePairGpu(
        layerEnthalpyDoubleSingle,
        multiplyDoubleSinglePairGpu(layerMassDoubleSingle, specificHeatDoubleSingle)
    );
}

// Reconstructs hydrostatic lower-layer mass between max(Phi_s_L, Phi_s_R) and max(Phi_12_L, Phi_12_R)
// as m_1* = min(m_1 * w_1, max(0, m_tot* - m_2*)) in 48-bit double-single (Audusse et al. 2004).
// Preserves both constant-ratio (m_1/m_2 = const, w_2 == w_1) and horizontal-interface (Phi_12 = const,
// w_2 == 1 >= w_1) resting states over mountains while enforcing 0 <= m_1* <= m_1 * w_1 on baroclinic
// internal shear modes (w_2 < w_1) so upper-layer mass cannot leak into m_1* and Rusanov damping stays positive.
float2 reconstructHydrostaticLowerMassDoubleSingleGpu(
    float2 lowerMassDoubleSingle,
    float2 lowerWeightDoubleSingle,
    float2 totalReconstructedMassDoubleSingle,
    float2 upperReconstructedMassDoubleSingle
) {
    if (lowerMassDoubleSingle.x + lowerMassDoubleSingle.y <= 0.0) {
        return float2(0.0, 0.0);
    }
    const float2 differenceDoubleSingle = subtractDoubleSinglePairGpu(
        totalReconstructedMassDoubleSingle,
        upperReconstructedMassDoubleSingle
    );
    if (differenceDoubleSingle.x + differenceDoubleSingle.y <= 0.0) {
        return float2(0.0, 0.0);
    }
    const float2 hydrostaticUpperBoundDoubleSingle = multiplyDoubleSinglePairGpu(
        lowerMassDoubleSingle,
        lowerWeightDoubleSingle
    );
    const float2 excessOverUpperBoundDoubleSingle = subtractDoubleSinglePairGpu(
        differenceDoubleSingle,
        hydrostaticUpperBoundDoubleSingle
    );
    if (excessOverUpperBoundDoubleSingle.x + excessOverUpperBoundDoubleSingle.y > 0.0) {
        return hydrostaticUpperBoundDoubleSingle;
    }
    return differenceDoubleSingle;
}

// Specific total hydrostatic dry energy h_tot = c_p * T + Phi_surface + 0.5 * |u|^2 [J/kg]
// (Suarez & Takacs 1995 §3.2 eq. 23; Berrisford et al. 2011 §4.4 eq. 9).
float computeLayerSpecificTotalEnergyGpu(
    float layerMass,
    float2 layerEnthalpyDoubleSingle,
    float3 layerMomentum,
    float surfaceGeopotentialJoulesPerKilogram
) {
    if (layerMass <= 0.0) {
        return 0.0;
    }
    return ((layerEnthalpyDoubleSingle.x + layerEnthalpyDoubleSingle.y) +
            0.5 * dot(layerMomentum, layerMomentum) / layerMass) / layerMass +
           surfaceGeopotentialJoulesPerKilogram;
}
