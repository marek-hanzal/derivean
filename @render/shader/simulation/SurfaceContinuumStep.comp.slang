// Cohesive Audusse (2004) well-balanced surface shallow-water + Coriolis + 48-bit enthalpy continuum shader (254 lines).
#include "simulation/PhaseEquilibriumCommon.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;   // x = fluidDepth, y = momentumEast, z = momentumNorth, w = temperatureKelvin
    float4 enthalpyAndRates;           // x = depth*T (high), y = dh/dt, z = dT/dt, w = solidFraction
    float4 substrateAndMaterial;       // x = bedrockElevation, y = gpuMaterialIndex, z = poreMoisture, w = cumulativeRadiatedDepthT (high)
    float4 precisionAndThermodynamics; // x = depth*T (low), y = cumulativeRadiated (low), z = thermoMaterialIndex, w = thermalColumnDepthMeters
};

struct SurfaceStepUniforms {
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 domainStepDeltaSeconds;
    float4 physicsParameters; // x = gravity, y = minimumTurbulentDragCoefficient, z = reserved, w = reserved
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceStepUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStatesInput : register(t0, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t1, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput : register(u0, space1);
#else
ConstantBuffer<SurfaceStepUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStatesInput;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

uint computeCellFlatIndex(uint domainIndex, uint eastIndex, uint northIndex) {
    return domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
}

// Well-balanced reflective outer boundary ghost (LeVeque 2002, §7.3.3): zero normal mass/enthalpy flux,
// exact lake-at-rest pressure balance, and zero non-physical wraparound across opposite 32 km domain edges (#90).
SurfaceCellState makeReflectiveBoundaryGhost(SurfaceCellState interiorState, bool interfaceAlongEast) {
    SurfaceCellState ghost = interiorState;
    if (interfaceAlongEast) {
        ghost.depthMomentumTemperature.y = -interiorState.depthMomentumTemperature.y;
    } else {
        ghost.depthMomentumTemperature.z = -interiorState.depthMomentumTemperature.z;
    }
    return ghost;
}

// Well-balanced Audusse et al. (2004) hydrostatic reconstruction + LeVeque (2002) Rusanov flux.
// Calling this identically from both sides guarantees bit-exact antisymmetric mass and enthalpy exchange.
float4 computeInterfaceFlux(
    SurfaceCellState leftState,
    SurfaceCellState rightState,
    bool interfaceAlongEast,
    float gravity,
    out float leftPressureOut,
    out float rightPressureOut
) {
    const float halfGravity = 0.5 * gravity;
    const float leftDepth = max(leftState.depthMomentumTemperature.x, 1.0e-3);
    const float rightDepth = max(rightState.depthMomentumTemperature.x, 1.0e-3);
    const float leftMobileDepth = leftDepth * computeMobileLiquidFraction(leftState.enthalpyAndRates.w);
    const float rightMobileDepth = rightDepth * computeMobileLiquidFraction(rightState.enthalpyAndRates.w);
    if (leftMobileDepth <= 0.0 && rightMobileDepth <= 0.0) {
        leftPressureOut = 0.0;
        rightPressureOut = 0.0;
        return float4(0.0, 0.0, 0.0, 0.0);
    }

    const float leftEffectiveBedrock = leftState.substrateAndMaterial.x + (leftDepth - leftMobileDepth);
    const float rightEffectiveBedrock = rightState.substrateAndMaterial.x + (rightDepth - rightMobileDepth);

    const float interfaceBedrock = max(leftEffectiveBedrock, rightEffectiveBedrock);
    const float leftReconstructedDepth = max(0.0, leftMobileDepth + leftEffectiveBedrock - interfaceBedrock);
    const float rightReconstructedDepth = max(0.0, rightMobileDepth + rightEffectiveBedrock - interfaceBedrock);

    const float leftVelocityNormal =
        (interfaceAlongEast ? leftState.depthMomentumTemperature.y : leftState.depthMomentumTemperature.z) / leftDepth;
    const float rightVelocityNormal =
        (interfaceAlongEast ? rightState.depthMomentumTemperature.y : rightState.depthMomentumTemperature.z) / rightDepth;
    const float leftVelocityTangent =
        (interfaceAlongEast ? leftState.depthMomentumTemperature.z : leftState.depthMomentumTemperature.y) / leftDepth;
    const float rightVelocityTangent =
        (interfaceAlongEast ? rightState.depthMomentumTemperature.z : rightState.depthMomentumTemperature.y) / rightDepth;

    const float waveSpeed = max(
        abs(leftVelocityNormal) + sqrt(gravity * leftReconstructedDepth),
        abs(rightVelocityNormal) + sqrt(gravity * rightReconstructedDepth)
    );

    const float leftFlux = leftReconstructedDepth * leftVelocityNormal;
    const float rightFlux = rightReconstructedDepth * rightVelocityNormal;
    const float depthFlux = 0.5 * (leftFlux + rightFlux) - 0.5 * waveSpeed * (rightReconstructedDepth - leftReconstructedDepth);

    const bool flowPositive = (depthFlux >= 0.0);
    const float upwindSpecificEnthalpy = flowPositive
        ? ((leftState.enthalpyAndRates.x + leftState.precisionAndThermodynamics.x) / leftDepth)
        : ((rightState.enthalpyAndRates.x + rightState.precisionAndThermodynamics.x) / rightDepth);
    const float enthalpyFlux = depthFlux * upwindSpecificEnthalpy;

    leftPressureOut = halfGravity * leftReconstructedDepth * leftReconstructedDepth;
    rightPressureOut = halfGravity * rightReconstructedDepth * rightReconstructedDepth;
    const float normalMomentumFlux =
        0.5 * (leftFlux * leftVelocityNormal + leftPressureOut + rightFlux * rightVelocityNormal + rightPressureOut) -
        0.5 * waveSpeed * (rightFlux - leftFlux);
    const float tangentMomentumFlux = depthFlux * (flowPositive ? leftVelocityTangent : rightVelocityTangent);

    return float4(depthFlux, normalMomentumFlux, tangentMomentumFlux, enthalpyFlux);
}

[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint eastIndex = dispatchThreadIdentifier.x;
    const uint northIndex = dispatchThreadIdentifier.y;
    const uint domainIndex = dispatchThreadIdentifier.z;
    if (eastIndex >= kDomainDimension || northIndex >= kDomainDimension || domainIndex >= 4u) {
        return;
    }

    const float spacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float referenceDepthMeters = uniforms.domainReferenceDepthsMeters[domainIndex];
    const float stepSeconds = uniforms.domainStepDeltaSeconds[domainIndex];
    const float gravity = uniforms.physicsParameters.x;
    const float inverseSpacing = 1.0 / spacingMeters;

    const uint centerIndex = computeCellFlatIndex(domainIndex, eastIndex, northIndex);
    const SurfaceCellState centerState = surfaceStatesInput[centerIndex];
    const SurfaceCellState eastNeighbor = (eastIndex + 1u < kDomainDimension)
        ? surfaceStatesInput[computeCellFlatIndex(domainIndex, eastIndex + 1u, northIndex)]
        : makeReflectiveBoundaryGhost(centerState, true);
    const SurfaceCellState westNeighbor = (eastIndex > 0u)
        ? surfaceStatesInput[computeCellFlatIndex(domainIndex, eastIndex - 1u, northIndex)]
        : makeReflectiveBoundaryGhost(centerState, true);
    const SurfaceCellState northNeighbor = (northIndex + 1u < kDomainDimension)
        ? surfaceStatesInput[computeCellFlatIndex(domainIndex, eastIndex, northIndex + 1u)]
        : makeReflectiveBoundaryGhost(centerState, false);
    const SurfaceCellState southNeighbor = (northIndex > 0u)
        ? surfaceStatesInput[computeCellFlatIndex(domainIndex, eastIndex, northIndex - 1u)]
        : makeReflectiveBoundaryGhost(centerState, false);

    const uint currentMaterialIndex = min(uint(centerState.substrateAndMaterial.y + 0.5), 127u);
    const uint thermoMaterialIndex =
        resolveStoredThermodynamicMaterialIndex(centerState.precisionAndThermodynamics.z, currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermoMaterialIndex];

    float eastLeftPressure, eastRightPressure;
    float westLeftPressure, westRightPressure;
    float northLeftPressure, northRightPressure;
    float southLeftPressure, southRightPressure;
    const float4 fluxEast = computeInterfaceFlux(centerState, eastNeighbor, true, gravity, eastLeftPressure, eastRightPressure);
    const float4 fluxWest = computeInterfaceFlux(westNeighbor, centerState, true, gravity, westLeftPressure, westRightPressure);
    const float4 fluxNorth = computeInterfaceFlux(centerState, northNeighbor, false, gravity, northLeftPressure, northRightPressure);
    const float4 fluxSouth = computeInterfaceFlux(southNeighbor, centerState, false, gravity, southLeftPressure, southRightPressure);

    const float depthRate = ((fluxWest.x - fluxEast.x) + (fluxSouth.x - fluxNorth.x)) * inverseSpacing;
    const float momentumEastRate =
        (((fluxWest.y - westRightPressure) - (fluxEast.y - eastLeftPressure)) + (fluxSouth.z - fluxNorth.z)) * inverseSpacing;
    const float momentumNorthRate =
        ((fluxWest.z - fluxEast.z) + ((fluxSouth.y - southRightPressure) - (fluxNorth.y - northLeftPressure))) * inverseSpacing;
    const float enthalpyRate = ((fluxWest.w - fluxEast.w) + (fluxSouth.w - fluxNorth.w)) * inverseSpacing;

    const float minimumDepth = max(1.0e-3, referenceDepthMeters * 0.15);
    const float updatedDepth = max(minimumDepth, centerState.depthMomentumTemperature.x + stepSeconds * depthRate);
    float conservedEnthalpyHigh = centerState.enthalpyAndRates.x;
    float conservedEnthalpyLow = centerState.precisionAndThermodynamics.x;
    addDoubleSingleFastMathSafe(conservedEnthalpyHigh, conservedEnthalpyLow, stepSeconds * enthalpyRate);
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

    // Mandatory Equilibration pass: derive true T, solidFraction, and material phase from conserved enthalpy.
    float updatedTemperature = clampedSpecificEnthalpy;
    float updatedSolidFraction = 0.0;
    uint updatedMaterialIndex = currentMaterialIndex;
    bool isRheologicallyLocked = false;
    equilibratePhaseFromEnthalpy(
        clampedSpecificEnthalpy,
        material,
        thermoMaterialIndex,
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
    const float temperatureRate = (updatedTemperature - centerState.depthMomentumTemperature.w) / max(stepSeconds, 1.0e-5);

    float updatedMomentumEast = 0.0;
    float updatedMomentumNorth = 0.0;
    if (!isRheologicallyLocked) {
        updatedMomentumEast = centerState.depthMomentumTemperature.y + stepSeconds * momentumEastRate;
        updatedMomentumNorth = centerState.depthMomentumTemperature.z + stepSeconds * momentumNorthRate;

        // Slice 3: Exact energy-conserving local f-plane Coriolis rotation (f = 2 * Omega * sin(latAnchor)).
        const float coriolisF = uniforms.physicsParameters.z;
        if (coriolisF != 0.0) {
            const float angle = coriolisF * stepSeconds;
            const float c = cos(angle);
            const float s = sin(angle);
            const float rotEast = c * updatedMomentumEast + s * updatedMomentumNorth;
            const float rotNorth = -s * updatedMomentumEast + c * updatedMomentumNorth;
            updatedMomentumEast = rotEast;
            updatedMomentumNorth = rotNorth;
        }

        const float viscosity = evaluateSuspensionViscosityPascalSeconds(material, updatedTemperature, updatedSolidFraction);
        const float kinematicViscosity = viscosity * material.densityAndThermodynamics.y;
        const float inverseDepth = 1.0 / updatedDepth;
        const float flowSpeed = sqrt(updatedMomentumEast * updatedMomentumEast + updatedMomentumNorth * updatedMomentumNorth) * inverseDepth;
        const float dragCoefficient = max(uniforms.physicsParameters.y, material.dragAndTemperatureBounds.x);
        const float molecularDrag = 3.0 * kinematicViscosity * inverseDepth * inverseDepth;
        const float turbulentDrag = dragCoefficient * flowSpeed * inverseDepth;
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
        float(thermoMaterialIndex),
        centerState.precisionAndThermodynamics.w
    );
    surfaceStatesOutput[centerIndex] = outputState;
}
