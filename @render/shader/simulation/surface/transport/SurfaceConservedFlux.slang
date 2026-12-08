#pragma once

#include "simulation/surface/transport/SurfaceTransportLimits.slang"
#include "simulation/surface/transport/SurfaceStencilCell.slang"
#include "simulation/HydrostaticReconstruction.slang"
#include "simulation/ContinuumViscosity.slang"
#include "simulation/DoubleSingleCommon.slang"
#include "simulation/radiation/RadiativeBudgetArithmetic.slang"

float4 computeInterfaceFlux(
    CompactStencilCell leftCell,
    CompactStencilCell rightCell,
    bool interfaceAlongEast,
    float gravity,
    float leftDonorOutflowScale,
    float rightDonorOutflowScale,
    out float leftPressureOut,
    out float rightPressureOut,
    out float lowerEnthalpyFlux
) {
    const float halfGravity = 0.5 * gravity;
    const float leftDepth = max(leftCell.kinematicsAndEnthalpy.x, 0.0);
    const float rightDepth = max(rightCell.kinematicsAndEnthalpy.x, 0.0);
    const float leftMobileDepth = leftDepth * computeMobileLiquidFraction(leftCell.thermodynamicsAndBedrock.x);
    const float rightMobileDepth = rightDepth * computeMobileLiquidFraction(rightCell.thermodynamicsAndBedrock.x);
    if (leftMobileDepth <= kDryDepthThresholdMeters && rightMobileDepth <= kDryDepthThresholdMeters) {
        leftPressureOut = 0.0;
        rightPressureOut = 0.0;
        lowerEnthalpyFlux = 0.0;
        return float4(0.0, 0.0, 0.0, 0.0);
    }

    const float leftImmobilizedDepth = max(0.0, leftDepth - leftMobileDepth);
    const float rightImmobilizedDepth = max(0.0, rightDepth - rightMobileDepth);
    float leftReconstructedDepth = 0.0;
    float rightReconstructedDepth = 0.0;
    reconstructHydrostaticInterfaceDepths(
        leftMobileDepth,
        rightMobileDepth,
        leftImmobilizedDepth,
        rightImmobilizedDepth,
        leftCell.thermodynamicsAndBedrock.y,
        rightCell.thermodynamicsAndBedrock.y,
        leftReconstructedDepth,
        rightReconstructedDepth
    );

    const float leftInverseVelocityDepth =
        (leftDepth > kDryDepthThresholdMeters) ? (1.0 / max(leftDepth, kVelocityDivisionDepthFloorMeters)) : 0.0;
    const float rightInverseVelocityDepth =
        (rightDepth > kDryDepthThresholdMeters) ? (1.0 / max(rightDepth, kVelocityDivisionDepthFloorMeters)) : 0.0;
    const float leftVelocityNormal =
        (interfaceAlongEast ? leftCell.kinematicsAndEnthalpy.y : leftCell.kinematicsAndEnthalpy.z) * leftInverseVelocityDepth;
    const float rightVelocityNormal =
        (interfaceAlongEast ? rightCell.kinematicsAndEnthalpy.y : rightCell.kinematicsAndEnthalpy.z) * rightInverseVelocityDepth;
    const float leftVelocityTangent =
        (interfaceAlongEast ? leftCell.kinematicsAndEnthalpy.z : leftCell.kinematicsAndEnthalpy.y) * leftInverseVelocityDepth;
    const float rightVelocityTangent =
        (interfaceAlongEast ? rightCell.kinematicsAndEnthalpy.z : rightCell.kinematicsAndEnthalpy.y) * rightInverseVelocityDepth;

    const float waveSpeed = max(
        abs(leftVelocityNormal) + sqrt(gravity * leftReconstructedDepth),
        abs(rightVelocityNormal) + sqrt(gravity * rightReconstructedDepth)
    );

    const float leftFlux = leftReconstructedDepth * leftVelocityNormal;
    const float rightFlux = rightReconstructedDepth * rightVelocityNormal;
    const float rawDepthFlux =
        0.5 * leftReconstructedDepth * (leftVelocityNormal + waveSpeed) +
        0.5 * rightReconstructedDepth * (rightVelocityNormal - waveSpeed);

    const bool flowPositive = (rawDepthFlux >= 0.0);
    const float fluxLimitScale =
        (rawDepthFlux > 0.0) ? leftDonorOutflowScale : ((rawDepthFlux < 0.0) ? rightDonorOutflowScale : 1.0);
    const float limitedDepthFlux = fluxLimitScale * rawDepthFlux;

    const float donorDepth = flowPositive ? leftDepth : rightDepth;
    const float2 donorEnthalpy = flowPositive
        ? float2(leftCell.kinematicsAndEnthalpy.w, leftCell.thermodynamicsAndBedrock.z)
        : float2(rightCell.kinematicsAndEnthalpy.w, rightCell.thermodynamicsAndBedrock.z);
    // Both cells use the same donor and limiter for each component. Summing the components here
    // would discard the thermal residual before it can move across the face. A positive donor
    // exports enthalpy with its mass even below the momentum cutoff.
    const float2 upwindSpecificEnthalpy =
        (donorDepth > 0.0) ? donorEnthalpy / donorDepth : float2(0.0, 0.0);
    const float2 enthalpyFlux = limitedDepthFlux * upwindSpecificEnthalpy;
    lowerEnthalpyFlux = enthalpyFlux.y;

    leftPressureOut = halfGravity * leftReconstructedDepth * leftReconstructedDepth;
    rightPressureOut = halfGravity * rightReconstructedDepth * rightReconstructedDepth;
    const float hydrostaticPressureFlux = 0.5 * (leftPressureOut + rightPressureOut);
    const float dynamicNormalMomentumFlux =
        0.5 * (leftFlux * leftVelocityNormal + rightFlux * rightVelocityNormal) -
        0.5 * waveSpeed * (rightFlux - leftFlux);
    const float normalMomentumFlux = hydrostaticPressureFlux + fluxLimitScale * dynamicNormalMomentumFlux;
    const float tangentMomentumFlux = limitedDepthFlux * (flowPositive ? leftVelocityTangent : rightVelocityTangent);

    return float4(limitedDepthFlux, normalMomentumFlux, tangentMomentumFlux, enthalpyFlux.x);
}
