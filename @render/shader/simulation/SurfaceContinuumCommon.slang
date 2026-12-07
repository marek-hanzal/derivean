// Cohesive Audusse et al. (2004) hydrostatic reconstruction with positivity-preserving flux limiting (#131),
// LeVeque (2002) Rusanov flux, Coriolis rotation, Savage-Hutter (1989) Coulomb friction, and 48-bit enthalpy
// cell update shared by single and dual-substep shaders (306 lines, #130, #131).
#include "simulation/PhaseEquilibriumCommon.slang"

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
// Symmetric per-face donor capacity share (4 * 0.2499 = 0.9996 < 1) guaranteeing FP32-safe non-negative depth
// across all 4 cardinal faces while remaining inactive below CFL 0.4998 (Audusse et al. 2004 §2-3, #131).
static const float kMaximumFaceOutflowFraction = 0.2499;

uint computeCellFlatIndex(uint domainIndex, uint eastIndex, uint northIndex) {
    return domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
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

// Well-balanced Audusse et al. (2004, §2-3) hydrostatic reconstruction + LeVeque (2002) Rusanov flux with
// shared symmetric positivity-preserving outflow limiting (#131).
// Calling this identically from both sides guarantees bit-exact antisymmetric mass and enthalpy exchange.
float4 computeInterfaceFlux(
    CompactStencilCell leftCell,
    CompactStencilCell rightCell,
    bool interfaceAlongEast,
    float gravity,
    float maximumFaceOutflowPerDepth,
    out float leftPressureOut,
    out float rightPressureOut
) {
    const float halfGravity = 0.5 * gravity;
    const float leftDepth = max(leftCell.kinematicsAndEnthalpy.x, 0.0);
    const float rightDepth = max(rightCell.kinematicsAndEnthalpy.x, 0.0);
    const float leftMobileDepth = leftDepth * computeMobileLiquidFraction(leftCell.thermodynamicsAndBedrock.x);
    const float rightMobileDepth = rightDepth * computeMobileLiquidFraction(rightCell.thermodynamicsAndBedrock.x);
    if (leftMobileDepth <= kDryDepthThresholdMeters && rightMobileDepth <= kDryDepthThresholdMeters) {
        leftPressureOut = 0.0;
        rightPressureOut = 0.0;
        return float4(0.0, 0.0, 0.0, 0.0);
    }

    const float leftEffectiveBedrock = leftCell.thermodynamicsAndBedrock.y + (leftDepth - leftMobileDepth);
    const float rightEffectiveBedrock = rightCell.thermodynamicsAndBedrock.y + (rightDepth - rightMobileDepth);

    const float interfaceBedrock = max(leftEffectiveBedrock, rightEffectiveBedrock);
    const float leftReconstructedDepth = max(0.0, leftMobileDepth + leftEffectiveBedrock - interfaceBedrock);
    const float rightReconstructedDepth = max(0.0, rightMobileDepth + rightEffectiveBedrock - interfaceBedrock);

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
        0.5 * (leftFlux + rightFlux) - 0.5 * waveSpeed * (rightReconstructedDepth - leftReconstructedDepth);

    const bool flowPositive = (rawDepthFlux >= 0.0);
    const float donorDepth = flowPositive ? leftDepth : rightDepth;
    const float donorMobileDepth =
        (donorDepth > kDryDepthThresholdMeters) ? (flowPositive ? leftMobileDepth : rightMobileDepth) : 0.0;
    const float absoluteRawDepthFlux = abs(rawDepthFlux);
    float limitedDepthFlux = rawDepthFlux;
    float fluxLimitScale = 1.0;
    if (maximumFaceOutflowPerDepth > 0.0 && absoluteRawDepthFlux > 0.0) {
        const float maximumOutflowFlux = donorMobileDepth * maximumFaceOutflowPerDepth;
        if (absoluteRawDepthFlux > maximumOutflowFlux) {
            fluxLimitScale = maximumOutflowFlux / absoluteRawDepthFlux;
            limitedDepthFlux = flowPositive ? maximumOutflowFlux : -maximumOutflowFlux;
        }
    }

    const float donorEnthalpy = flowPositive
        ? (leftCell.kinematicsAndEnthalpy.w + leftCell.thermodynamicsAndBedrock.z)
        : (rightCell.kinematicsAndEnthalpy.w + rightCell.thermodynamicsAndBedrock.z);
    const float upwindSpecificEnthalpy =
        (donorDepth > kDryDepthThresholdMeters) ? (donorEnthalpy / donorDepth) : 0.0;
    const float enthalpyFlux = limitedDepthFlux * upwindSpecificEnthalpy;

    leftPressureOut = halfGravity * leftReconstructedDepth * leftReconstructedDepth;
    rightPressureOut = halfGravity * rightReconstructedDepth * rightReconstructedDepth;
    const float hydrostaticPressureFlux = 0.5 * (leftPressureOut + rightPressureOut);
    const float dynamicNormalMomentumFlux =
        0.5 * (leftFlux * leftVelocityNormal + rightFlux * rightVelocityNormal) -
        0.5 * waveSpeed * (rightFlux - leftFlux);
    const float normalMomentumFlux = hydrostaticPressureFlux + fluxLimitScale * dynamicNormalMomentumFlux;
    const float tangentMomentumFlux = limitedDepthFlux * (flowPositive ? leftVelocityTangent : rightVelocityTangent);

    return float4(limitedDepthFlux, normalMomentumFlux, tangentMomentumFlux, enthalpyFlux);
}

SurfaceCellState advanceSurfaceCellSubstep(
    SurfaceCellState centerState,
    CompactStencilCell centerStencil,
    CompactStencilCell eastNeighbor,
    CompactStencilCell westNeighbor,
    CompactStencilCell northNeighbor,
    CompactStencilCell southNeighbor,
    float spacingMeters,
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
    const float maximumFaceOutflowPerDepth =
        (stepSeconds > 0.0) ? (kMaximumFaceOutflowFraction * spacingMeters / stepSeconds) : 0.0;

    float eastLeftPressure, eastRightPressure;
    float westLeftPressure, westRightPressure;
    float northLeftPressure, northRightPressure;
    float southLeftPressure, southRightPressure;
    const float4 fluxEast = computeInterfaceFlux(
        centerStencil, eastNeighbor, true, gravity, maximumFaceOutflowPerDepth, eastLeftPressure, eastRightPressure
    );
    const float4 fluxWest = computeInterfaceFlux(
        westNeighbor, centerStencil, true, gravity, maximumFaceOutflowPerDepth, westLeftPressure, westRightPressure
    );
    const float4 fluxNorth = computeInterfaceFlux(
        centerStencil, northNeighbor, false, gravity, maximumFaceOutflowPerDepth, northLeftPressure, northRightPressure
    );
    const float4 fluxSouth = computeInterfaceFlux(
        southNeighbor, centerStencil, false, gravity, maximumFaceOutflowPerDepth, southLeftPressure, southRightPressure
    );

    const float depthRate = ((fluxWest.x - fluxEast.x) + (fluxSouth.x - fluxNorth.x)) * inverseSpacing;
    const float momentumEastRate =
        (((fluxWest.y - westRightPressure) - (fluxEast.y - eastLeftPressure)) + (fluxSouth.z - fluxNorth.z)) * inverseSpacing;
    const float momentumNorthRate =
        ((fluxWest.z - fluxEast.z) + ((fluxSouth.y - southRightPressure) - (fluxNorth.y - northLeftPressure))) * inverseSpacing;
    const float enthalpyRate = ((fluxWest.w - fluxEast.w) + (fluxSouth.w - fluxNorth.w)) * inverseSpacing;

    // Shared symmetric outflow limiting guarantees centerDepth + stepSeconds * depthRate >= 0;
    // max(0.0, ...) guards only against signed -0.0 without injecting fluid mass (Audusse et al. 2004 §2-3, #131).
    const float updatedDepth = max(0.0, centerDepth + stepSeconds * depthRate);
    float conservedEnthalpyHigh = centerState.enthalpyAndRates.x;
    float conservedEnthalpyLow = centerState.precisionAndThermodynamics.x;
    addDoubleSingleFastMathSafe(conservedEnthalpyHigh, conservedEnthalpyLow, stepSeconds * enthalpyRate);

    float updatedTemperature = centerState.depthMomentumTemperature.w;
    float updatedSolidFraction = centerState.enthalpyAndRates.w;
    uint updatedMaterialIndex = currentMaterialIndex;
    bool isRheologicallyLocked = (updatedSolidFraction >= kRheologicalLockupSolidFraction);
    if (updatedDepth > kDryDepthThresholdMeters) {
        const float rawSpecificEnthalpy = (conservedEnthalpyHigh + conservedEnthalpyLow) / updatedDepth;
        const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(material);
        const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);
        const float clampedSpecificEnthalpy = clamp(
            rawSpecificEnthalpy,
            minimumSpecificEnthalpy,
            maximumSpecificEnthalpy
        );
        if (clampedSpecificEnthalpy != rawSpecificEnthalpy) {
            conservedEnthalpyHigh = updatedDepth * clampedSpecificEnthalpy;
            conservedEnthalpyLow = 0.0;
        }

        // Mandatory Equilibration pass: derive true temperature, solidFraction, and material phase from conserved enthalpy.
        equilibratePhaseFromEnthalpy(
            clampedSpecificEnthalpy,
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
    const float temperatureRate = (updatedTemperature - centerState.depthMomentumTemperature.w) / max(stepSeconds, 1.0e-5);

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

        const float viscosity = evaluateSuspensionViscosityPascalSeconds(material, updatedTemperature, updatedSolidFraction);
        const float kinematicViscosity = viscosity * material.densityAndThermodynamics.y;
        const float inverseDragDepth = 1.0 / max(updatedDepth, kVelocityDivisionDepthFloorMeters);
        const float flowSpeed =
            sqrt(updatedMomentumEast * updatedMomentumEast + updatedMomentumNorth * updatedMomentumNorth) * inverseDragDepth;
        const float dragCoefficient = max(minimumTurbulentDragCoefficient, material.dragAndTemperatureBounds.x);
        const float molecularDrag = 3.0 * kinematicViscosity * inverseDragDepth * inverseDragDepth;
        const float turbulentDrag = dragCoefficient * flowSpeed * inverseDragDepth;
        const float dampingScale = 1.0 / (1.0 + stepSeconds * (molecularDrag + turbulentDrag));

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
    }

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
