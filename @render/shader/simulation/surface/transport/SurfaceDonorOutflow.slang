#pragma once

#include "simulation/surface/transport/SurfaceTransportLimits.slang"
#include "simulation/surface/transport/SurfaceDepthFlux.slang"

bool cellMayExceedPositivityBound(CompactStencilCell cell, float gravity, float maximumSafeWaveSpeed) {
    const float depth = max(cell.kinematicsAndEnthalpy.x, 0.0);
    if (depth <= 0.0) {
        return false;
    }
    const float mobileDepth = depth * computeMobileLiquidFraction(cell.thermodynamicsAndBedrock.x);
    const float inverseVelocityDepth =
        (depth > kDryDepthThresholdMeters) ? (1.0 / max(depth, kVelocityDivisionDepthFloorMeters)) : 0.0;
    const float maximumAxisSpeed =
        max(abs(cell.kinematicsAndEnthalpy.y), abs(cell.kinematicsAndEnthalpy.z)) * inverseVelocityDepth;
    return !((maximumAxisSpeed + sqrt(gravity * mobileDepth)) <= maximumSafeWaveSpeed);
}

// Zalesak (1979) FCT-style multidimensional donor total-outflow-sum positivity scale across all 4 cardinal faces (#131).
// Returns 1.0 whenever total positive outflow <= (1 - epsilon) * mobileDepth * spacing / stepSeconds, and scales
// all outgoing faces of this donor cell uniformly otherwise. Both cells sharing an interface apply the upwind donor's
// identical scale, guaranteeing bit-exact mass and enthalpy conservation alongside unconditional depth non-negativity.
float computeDonorOutflowScale(
    CompactStencilCell centerCell,
    CompactStencilCell eastNeighbor,
    CompactStencilCell westNeighbor,
    CompactStencilCell northNeighbor,
    CompactStencilCell southNeighbor,
    float gravity,
    float maximumTotalOutflowPerDepth
) {
    if (maximumTotalOutflowPerDepth <= 0.0) {
        return 1.0;
    }
    const float centerDepth = max(centerCell.kinematicsAndEnthalpy.x, 0.0);
    if (centerDepth <= 0.0) {
        return 0.0;
    }
    const float centerMobileDepth = centerDepth * computeMobileLiquidFraction(centerCell.thermodynamicsAndBedrock.x);
    if (centerMobileDepth <= 0.0) {
        return 0.0;
    }

    const float rawEastFlux = computeRawInterfaceDepthFlux(centerCell, eastNeighbor, true, gravity);
    const float rawWestFlux = computeRawInterfaceDepthFlux(westNeighbor, centerCell, true, gravity);
    const float rawNorthFlux = computeRawInterfaceDepthFlux(centerCell, northNeighbor, false, gravity);
    const float rawSouthFlux = computeRawInterfaceDepthFlux(southNeighbor, centerCell, false, gravity);

    const float totalPositiveOutflow =
        max(rawEastFlux, 0.0) + max(-rawWestFlux, 0.0) +
        max(rawNorthFlux, 0.0) + max(-rawSouthFlux, 0.0);
    const float maximumAllowableOutflow = centerMobileDepth * maximumTotalOutflowPerDepth;
    if (totalPositiveOutflow <= maximumAllowableOutflow) {
        return 1.0;
    }
    return min(1.0, maximumAllowableOutflow / totalPositiveOutflow);
}

// Well-balanced Audusse et al. (2004, §2.1-2.2) hydrostatic reconstruction + LeVeque (2002) Rusanov flux with
// shared Zalesak (1979) donor-sum positivity-preserving outflow limiting (#131).
// Calling this identically from both sides guarantees bit-exact antisymmetric mass and enthalpy exchange.
