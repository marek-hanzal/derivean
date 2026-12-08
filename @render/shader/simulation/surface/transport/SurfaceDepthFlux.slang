#pragma once

#include "simulation/surface/transport/SurfaceTransportLimits.slang"
#include "simulation/surface/transport/SurfaceStencilCell.slang"
#include "simulation/HydrostaticReconstruction.slang"
#include "simulation/ContinuumViscosity.slang"

// Raw Audusse et al. (2004, §2.1-2.2) hydrostatic-reconstruction + LeVeque (2002) Rusanov interface depth flux.
// Positive flux transfers mass from leftCell to rightCell; negative flux transfers mass from rightCell to leftCell.
float computeRawInterfaceDepthFlux(
    CompactStencilCell leftCell,
    CompactStencilCell rightCell,
    bool interfaceAlongEast,
    float gravity
) {
    const float leftDepth = max(leftCell.kinematicsAndEnthalpy.x, 0.0);
    const float rightDepth = max(rightCell.kinematicsAndEnthalpy.x, 0.0);
    const float leftMobileDepth = leftDepth * computeMobileLiquidFraction(leftCell.thermodynamicsAndBedrock.x);
    const float rightMobileDepth = rightDepth * computeMobileLiquidFraction(rightCell.thermodynamicsAndBedrock.x);
    if (leftMobileDepth <= kDryDepthThresholdMeters && rightMobileDepth <= kDryDepthThresholdMeters) {
        return 0.0;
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

    const float waveSpeed = max(
        abs(leftVelocityNormal) + sqrt(gravity * leftReconstructedDepth),
        abs(rightVelocityNormal) + sqrt(gravity * rightReconstructedDepth)
    );

    return 0.5 * leftReconstructedDepth * (leftVelocityNormal + waveSpeed) +
           0.5 * rightReconstructedDepth * (rightVelocityNormal - waveSpeed);
}

// Conservative per-cell wave-speed predicate for the workgroup positivity fast path (#131).
// Returns false only when the cell is strictly guaranteed to stay within the 0.499 CFL bound (NaN-safe).
