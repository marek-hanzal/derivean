// Cohesive Audusse et al. (2004) elevation-shift-invariant hydrostatic reconstruction, LeVeque (2002) Rusanov flux,
// Zalesak (1979) donor total-outflow-sum positivity limiter with exact workgroup CFL fast-path bound (#131), shared
// tile halo indexers, Coriolis rotation, Savage-Hutter (1989) Coulomb friction, and 48-bit enthalpy cell update
// shared by single and dual-substep shaders (527 lines, #130, #131, #175, #226).
#include "simulation/ContinuumViscosity.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;   // x = fluidDepth, y = momentumEast, z = momentumNorth, w = temperatureKelvin
    float4 enthalpyAndRates;           // x = depth*T (high), y = dh/dt, z = dT/dt, w = solidFraction
    float4 substrateAndMaterial;       // x = bedrockElevation, y = gpuMaterialIndex, z = poreMoisture, w = cumulativeRadiatedDepthT (high)
    float4 precisionAndThermodynamics; // x = depth*T (low), y = cumulativeRadiated (low), z = thermodynamicMaterialIndex, w = thermalColumnDepthMeters
};

struct SurfaceStepUniforms {
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 domainStepDeltaSeconds;
    float4 physicsParameters; // x = gravity, y = minimumTurbulentDragCoefficient, z = coriolisParameter, w = reserved
};

struct CompactStencilCell {
    float4 kinematicsAndEnthalpy;    // x = fluidDepth, y = momentumEast, z = momentumNorth, w = enthalpyHigh
    float4 thermodynamicsAndBedrock; // x = solidFraction, y = bedrockElevation, z = enthalpyLow, w = 0
};

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;
// Division-only depth floor for velocity and basal-drag denominators; never applied to authoritative fluid depth (#131).
static const float kVelocityDivisionDepthFloorMeters = 1.0e-3;
// Dry-cell cutoff below which fluid mass is zero for specific-enthalpy division and momentum retention (#131).
static const float kDryDepthThresholdMeters = 1.0e-12;
// FP32-safe donor total-outflow budget fraction (1 - epsilon = 0.9999 < 1) for Zalesak (1979) FCT-style
// multidimensional donor-sum positivity limiting across all 4 cardinal faces (#131).
// Guarantees h_next >= h - 0.9999 * h_mobile >= 0 unconditionally while remaining strictly inactive (scale == 1.0)
// whenever dt * sum_4(max(outflow, 0)) / dx <= 0.9999 * h_mobile: inactive for all 1D unidirectional flows up to
// CFL <= 0.9999 and for all 2D four-face outflows with CFL_east + CFL_north <= 0.9999 (CFL_max <= 0.49995,
// covering the entire 2D explicit Rusanov CFL <= 0.5 stability region and the 0.30 dispatch target).
static const float kDonorTotalOutflowFraction = 0.9999;
// Exact workgroup fast-path CFL threshold (0.499 < 0.5 * 0.9999 = 0.49995): because every Rusanov opposite-face
// outflow pair satisfies max(F_east, 0) + max(-F_west, 0) <= h_mobile * a_tile, when every cell in the padded
// tile has max(|u|, |v|) + sqrt(g * h_mobile) <= 0.499 * dx / dt, total 4-face outflow <= 0.998 * h_mobile * dx / dt
// < 0.9999 * h_mobile * dx / dt, so every cell in the workgroup has donorOutflowScale == 1.0 bit-identically (#131).
static const float kWorkgroupPositivityFastPathCourantLimit = 0.499;

uint computeCellFlatIndex(uint domainIndex, uint eastIndex, uint northIndex) {
    return domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
}

// Maps haloThreadIndex in [0..143] onto the 144 two-ring perimeter cells surrounding [2..17]x[2..17] in a 20x20 tile.
void computeTwoRingHaloTileCoordinates(uint haloThreadIndex, out uint haloTileEast, out uint haloTileNorth) {
    if (haloThreadIndex < 40u) {
        haloTileEast = haloThreadIndex % 20u;
        haloTileNorth = haloThreadIndex / 20u;
    } else if (haloThreadIndex < 80u) {
        const uint haloStripOffset = haloThreadIndex - 40u;
        haloTileEast = haloStripOffset % 20u;
        haloTileNorth = 18u + (haloStripOffset / 20u);
    } else if (haloThreadIndex < 112u) {
        const uint haloStripOffset = haloThreadIndex - 80u;
        haloTileEast = haloStripOffset & 1u;
        haloTileNorth = 2u + (haloStripOffset >> 1u);
    } else {
        const uint haloStripOffset = haloThreadIndex - 112u;
        haloTileEast = 18u + (haloStripOffset & 1u);
        haloTileNorth = 2u + (haloStripOffset >> 1u);
    }
}

// Maps haloThreadIndex in [0..63] onto the 64 cardinal 1-ring perimeter cells surrounding [1..16]x[1..16] in an 18x18 tile.
void computeOneRingScaleHaloCoordinates(uint haloThreadIndex, out uint scaleHaloEast, out uint scaleHaloNorth) {
    if (haloThreadIndex < 16u) {
        scaleHaloEast = 1u + haloThreadIndex;
        scaleHaloNorth = 0u;
    } else if (haloThreadIndex < 32u) {
        scaleHaloEast = 1u + (haloThreadIndex - 16u);
        scaleHaloNorth = 17u;
    } else if (haloThreadIndex < 48u) {
        scaleHaloEast = 0u;
        scaleHaloNorth = 1u + (haloThreadIndex - 32u);
    } else {
        scaleHaloEast = 17u;
        scaleHaloNorth = 1u + (haloThreadIndex - 48u);
    }
}

CompactStencilCell packStencilCell(SurfaceCellState cellState) {
    CompactStencilCell packedCell;
    packedCell.kinematicsAndEnthalpy = float4(
        cellState.depthMomentumTemperature.x,
        cellState.depthMomentumTemperature.y,
        cellState.depthMomentumTemperature.z,
        cellState.enthalpyAndRates.x
    );
    packedCell.thermodynamicsAndBedrock = float4(
        cellState.enthalpyAndRates.w,
        cellState.substrateAndMaterial.x,
        cellState.precisionAndThermodynamics.x,
        0.0
    );
    return packedCell;
}

// Well-balanced reflective outer boundary ghost (LeVeque 2002, §7.3.3): zero normal mass/enthalpy flux,
// exact lake-at-rest pressure balance, and zero non-physical wraparound across opposite 32 km domain edges (#90).
CompactStencilCell makeReflectiveBoundaryGhost(CompactStencilCell interiorCell, bool interfaceAlongEast) {
    CompactStencilCell ghostCell = interiorCell;
    if (interfaceAlongEast) {
        ghostCell.kinematicsAndEnthalpy.y = -interiorCell.kinematicsAndEnthalpy.y;
    } else {
        ghostCell.kinematicsAndEnthalpy.z = -interiorCell.kinematicsAndEnthalpy.z;
    }
    return ghostCell;
}

// Elevation-shift-invariant Audusse et al. (2004, §2.1-2.2) hydrostatic depth reconstruction (Sterbenz 1974; #131).
// Evaluates the effective-bedrock step via pairwise differences (b_R - b_L) + (s_R - s_L) instead of
// (h_mobile + b) - max(b_L, b_R) so that elevated flat beds cancel to exact 0.0 and elevated slopes preserve full
// FP32 mobile-depth precision while guaranteeing 0 <= reconstructedDepth <= mobileDepth unconditionally.
void reconstructHydrostaticInterfaceDepths(
    float leftMobileDepth,
    float rightMobileDepth,
    float leftImmobilizedDepth,
    float rightImmobilizedDepth,
    float leftBedrockElevation,
    float rightBedrockElevation,
    out float leftReconstructedDepthOut,
    out float rightReconstructedDepthOut
) {
    const float effectiveBedrockRiseToRight =
        (rightBedrockElevation - leftBedrockElevation) + (rightImmobilizedDepth - leftImmobilizedDepth);
    const float bedrockStepUpForLeft = max(0.0, effectiveBedrockRiseToRight);
    const float bedrockStepUpForRight = max(0.0, -effectiveBedrockRiseToRight);
    leftReconstructedDepthOut = min(leftMobileDepth, max(0.0, leftMobileDepth - bedrockStepUpForLeft));
    rightReconstructedDepthOut = min(rightMobileDepth, max(0.0, rightMobileDepth - bedrockStepUpForRight));
}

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
    // would discard the thermal residual before it can move across the face.
    const float2 upwindSpecificEnthalpy =
        (donorDepth > kDryDepthThresholdMeters) ? donorEnthalpy / donorDepth : float2(0.0, 0.0);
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

SurfaceCellState advanceSurfaceCellSubstep(
    SurfaceCellState centerState,
    CompactStencilCell centerStencil,
    CompactStencilCell eastNeighbor,
    CompactStencilCell westNeighbor,
    CompactStencilCell northNeighbor,
    CompactStencilCell southNeighbor,
    float centerDonorOutflowScale,
    float eastDonorOutflowScale,
    float westDonorOutflowScale,
    float northDonorOutflowScale,
    float southDonorOutflowScale,
    float inverseSpacing,
    float stepSeconds,
    float gravity,
    float minimumTurbulentDragCoefficient,
    float coriolisParameter,
    StructuredBuffer<GpuMaterialParameters> materialTable
) {
    const uint currentMaterialIndex = min(uint(centerState.substrateAndMaterial.y + 0.5), 127u);
    const uint thermodynamicMaterialIndex =
        resolveStoredThermodynamicMaterialIndex(centerState.precisionAndThermodynamics.z, currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermodynamicMaterialIndex];
    const float centerDepth = max(centerState.depthMomentumTemperature.x, 0.0);

    float eastLeftPressure, eastRightPressure;
    float westLeftPressure, westRightPressure;
    float northLeftPressure, northRightPressure;
    float southLeftPressure, southRightPressure;
    float eastLowerEnthalpyFlux, westLowerEnthalpyFlux, northLowerEnthalpyFlux, southLowerEnthalpyFlux;
    const float4 fluxEast = computeInterfaceFlux(
        centerStencil, eastNeighbor, true, gravity, centerDonorOutflowScale, eastDonorOutflowScale,
        eastLeftPressure, eastRightPressure, eastLowerEnthalpyFlux
    );
    const float4 fluxWest = computeInterfaceFlux(
        westNeighbor, centerStencil, true, gravity, westDonorOutflowScale, centerDonorOutflowScale,
        westLeftPressure, westRightPressure, westLowerEnthalpyFlux
    );
    const float4 fluxNorth = computeInterfaceFlux(
        centerStencil, northNeighbor, false, gravity, centerDonorOutflowScale, northDonorOutflowScale,
        northLeftPressure, northRightPressure, northLowerEnthalpyFlux
    );
    const float4 fluxSouth = computeInterfaceFlux(
        southNeighbor, centerStencil, false, gravity, southDonorOutflowScale, centerDonorOutflowScale,
        southLeftPressure, southRightPressure, southLowerEnthalpyFlux
    );

    const float depthRate = ((fluxWest.x - fluxEast.x) + (fluxSouth.x - fluxNorth.x)) * inverseSpacing;
    const float momentumEastRate =
        (((fluxWest.y - westRightPressure) - (fluxEast.y - eastLeftPressure)) + (fluxSouth.z - fluxNorth.z)) * inverseSpacing;
    const float momentumNorthRate =
        ((fluxWest.z - fluxEast.z) + ((fluxSouth.y - southRightPressure) - (fluxNorth.y - northLeftPressure))) * inverseSpacing;
    const float enthalpyRate = ((fluxWest.w - fluxEast.w) + (fluxSouth.w - fluxNorth.w)) * inverseSpacing;
    const float lowerEnthalpyRate =
        ((westLowerEnthalpyFlux - eastLowerEnthalpyFlux) + (southLowerEnthalpyFlux - northLowerEnthalpyFlux)) * inverseSpacing;

    // Shared donor-sum outflow limiting guarantees centerDepth + stepSeconds * depthRate >= 0;
    // max(0.0, ...) guards only against signed -0.0 without injecting fluid mass (Zalesak 1979, #131).
    const float updatedDepth = max(0.0, centerDepth + stepSeconds * depthRate);
    float conservedEnthalpyHigh = centerState.enthalpyAndRates.x;
    float conservedEnthalpyLow = 0.0;
    // Save the upper update's roundoff before adding both the stored and transported thermal residuals.
    addDoubleSingleFastMathSafe(conservedEnthalpyHigh, conservedEnthalpyLow, stepSeconds * enthalpyRate);
    addDoubleSingleFastMathSafe(
        conservedEnthalpyHigh,
        conservedEnthalpyLow,
        centerState.precisionAndThermodynamics.x + stepSeconds * lowerEnthalpyRate
    );

    float updatedTemperature = centerState.depthMomentumTemperature.w;
    float updatedSolidFraction = centerState.enthalpyAndRates.w;
    uint updatedMaterialIndex = currentMaterialIndex;
    bool isRheologicallyLocked = (updatedSolidFraction >= kRheologicalLockupSolidFraction);
    float specificEnthalpyBeforeResistance = 0.0;
    float maximumSpecificEnthalpy = 0.0;
    if (updatedDepth > kDryDepthThresholdMeters) {
        const float rawSpecificEnthalpy = (conservedEnthalpyHigh + conservedEnthalpyLow) / updatedDepth;
        const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(material);
        maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);
        specificEnthalpyBeforeResistance = clamp(
            rawSpecificEnthalpy,
            minimumSpecificEnthalpy,
            maximumSpecificEnthalpy
        );
        if (specificEnthalpyBeforeResistance != rawSpecificEnthalpy) {
            conservedEnthalpyHigh = updatedDepth * specificEnthalpyBeforeResistance;
            conservedEnthalpyLow = 0.0;
        }

        // Mandatory Equilibration pass: derive true temperature, solidFraction, and material phase from conserved enthalpy.
        equilibratePhaseFromEnthalpy(
            specificEnthalpyBeforeResistance,
            material,
            thermodynamicMaterialIndex,
            updatedTemperature,
            updatedSolidFraction,
            updatedMaterialIndex,
            isRheologicallyLocked
        );
        updatedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
            currentMaterialIndex,
            centerState.enthalpyAndRates.w,
            updatedMaterialIndex,
            isRheologicallyLocked
        );
    } else if (updatedDepth <= 0.0) {
        conservedEnthalpyHigh = 0.0;
        conservedEnthalpyLow = 0.0;
    }
    float updatedMomentumEast = 0.0;
    float updatedMomentumNorth = 0.0;
    if (!isRheologicallyLocked && updatedDepth > kDryDepthThresholdMeters) {
        updatedMomentumEast = centerState.depthMomentumTemperature.y + stepSeconds * momentumEastRate;
        updatedMomentumNorth = centerState.depthMomentumTemperature.z + stepSeconds * momentumNorthRate;

        // Slice 3: Exact energy-conserving local f-plane Coriolis rotation (f = 2 * Omega * sin(latitude)).
        if (coriolisParameter != 0.0) {
            const float rotationAngle = coriolisParameter * stepSeconds;
            const float cosineAngle = cos(rotationAngle);
            const float sineAngle = sin(rotationAngle);
            const float rotatedMomentumEast = cosineAngle * updatedMomentumEast + sineAngle * updatedMomentumNorth;
            const float rotatedMomentumNorth = -sineAngle * updatedMomentumEast + cosineAngle * updatedMomentumNorth;
            updatedMomentumEast = rotatedMomentumEast;
            updatedMomentumNorth = rotatedMomentumNorth;
        }

        const float viscosity = evaluateSuspensionViscosityPascalSeconds(material, thermodynamicMaterialIndex, updatedTemperature, updatedSolidFraction);
        const float kinematicViscosity = viscosity * material.densityAndThermodynamics.y;
        const float inverseDragDepth = 1.0 / max(updatedDepth, kVelocityDivisionDepthFloorMeters);
        const float flowSpeed =
            sqrt(updatedMomentumEast * updatedMomentumEast + updatedMomentumNorth * updatedMomentumNorth) * inverseDragDepth;
        const float dragCoefficient = max(minimumTurbulentDragCoefficient, material.dragAndTemperatureBounds.x);
        const float molecularDrag = 3.0 * kinematicViscosity * inverseDragDepth * inverseDragDepth;
        const float turbulentDrag = dragCoefficient * flowSpeed * inverseDragDepth;
        const float dampingScale = 1.0 / (1.0 + stepSeconds * (molecularDrag + turbulentDrag));

        const float2 momentumBeforeResistance = float2(updatedMomentumEast, updatedMomentumNorth);
        updatedMomentumEast *= dampingScale;
        updatedMomentumNorth *= dampingScale;

        // Savage & Hutter (1989) Coulomb basal friction for granular materials (sand, snow, avalanches).
        const float coulombTangent = material.dragAndTemperatureBounds.y;
        if (coulombTangent > 0.0 && flowSpeed > 0.0) {
            const float dampedSpeed = flowSpeed * dampingScale;
            const float coulombDeceleration = coulombTangent * gravity * stepSeconds;
            const float granularScale = (dampedSpeed <= coulombDeceleration) ? 0.0 : ((dampedSpeed - coulombDeceleration) / dampedSpeed);
            updatedMomentumEast *= granularScale;
            updatedMomentumNorth *= granularScale;
        }

        // Cantwell (2022), Chapters 6–7: work dissipated by local resistance heats the column.
        // The difference of squares uses the momenta before and after damping, excluding Coriolis rotation.
        const float2 momentumAfterResistance = float2(updatedMomentumEast, updatedMomentumNorth);
        const float dissipatedDepthEnthalpy = dot(
            momentumBeforeResistance - momentumAfterResistance,
            momentumBeforeResistance + momentumAfterResistance
        ) / (2.0 * updatedDepth * material.heatCapacityAndConductivity.x);
        if (dissipatedDepthEnthalpy > 0.0) {
            const float availableDepthEnthalpy = -computeDoubleSingleProductResidual(
                conservedEnthalpyHigh, conservedEnthalpyLow, updatedDepth, maximumSpecificEnthalpy
            );
            addDoubleSingleFastMathSafe(
                conservedEnthalpyHigh, conservedEnthalpyLow, min(dissipatedDepthEnthalpy, max(0.0, availableDepthEnthalpy))
            );
            const float heatedSpecificEnthalpy = min(
                maximumSpecificEnthalpy, (conservedEnthalpyHigh + conservedEnthalpyLow) / updatedDepth
            );
            if (heatedSpecificEnthalpy != specificEnthalpyBeforeResistance) {
                equilibratePhaseFromEnthalpy(
                    heatedSpecificEnthalpy, material, thermodynamicMaterialIndex, updatedTemperature,
                    updatedSolidFraction, updatedMaterialIndex, isRheologicallyLocked
                );
            }
        }
    }

    const float temperatureRate = (updatedTemperature - centerState.depthMomentumTemperature.w) / max(stepSeconds, 1.0e-5);
    SurfaceCellState outputState;
    outputState.depthMomentumTemperature = float4(updatedDepth, updatedMomentumEast, updatedMomentumNorth, updatedTemperature);
    outputState.enthalpyAndRates = float4(conservedEnthalpyHigh, depthRate, temperatureRate, updatedSolidFraction);
    outputState.substrateAndMaterial = float4(
        centerState.substrateAndMaterial.x,
        float(updatedMaterialIndex),
        centerState.substrateAndMaterial.z,
        centerState.substrateAndMaterial.w
    );
    outputState.precisionAndThermodynamics = float4(
        conservedEnthalpyLow,
        centerState.precisionAndThermodynamics.y,
        float(thermodynamicMaterialIndex),
        centerState.precisionAndThermodynamics.w
    );
    return outputState;
}
