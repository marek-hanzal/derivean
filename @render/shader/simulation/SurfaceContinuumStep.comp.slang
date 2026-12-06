struct GpuMaterialParameters {
    float4 densityAndThermodynamics;
    float4 rheologyParameters;
    float4 dragAndTemperatureBounds;
    float4 opticalSurfaceAndEmission;
    float4 heatCapacityAndConductivity;
};

struct SurfaceCellState {
    float4 depthMomentumTemperature; // x = fluidDepth, y = momentumEast, z = momentumNorth, w = temperatureKelvin
    float4 enthalpyAndRates;         // x = depth*T, y = dh/dt, z = dT/dt, w = solidFraction
    float4 substrateAndMaterial;     // x = bedrockElevation, y = gpuMaterialIndex, z = poreMoisture, w = reserved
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
    return domainIndex * kCellsPerDomain + (northIndex & 511u) * kDomainDimension + (eastIndex & 511u);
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
    const float leftBedrock = leftState.substrateAndMaterial.x;
    const float rightBedrock = rightState.substrateAndMaterial.x;

    const float interfaceBedrock = max(leftBedrock, rightBedrock);
    const float leftReconstructedDepth = max(0.0, leftDepth + leftBedrock - interfaceBedrock);
    const float rightReconstructedDepth = max(0.0, rightDepth + rightBedrock - interfaceBedrock);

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
    const float upwindTemperature = flowPositive ? leftState.depthMomentumTemperature.w : rightState.depthMomentumTemperature.w;
    const float enthalpyFlux = depthFlux * upwindTemperature;

    leftPressureOut = halfGravity * leftReconstructedDepth * leftReconstructedDepth;
    rightPressureOut = halfGravity * rightReconstructedDepth * rightReconstructedDepth;
    const float normalMomentumFlux =
        0.5 * (leftFlux * leftVelocityNormal + leftPressureOut + rightFlux * rightVelocityNormal + rightPressureOut) -
        0.5 * waveSpeed * (rightFlux - leftFlux);
    const float tangentMomentumFlux = depthFlux * (flowPositive ? leftVelocityTangent : rightVelocityTangent);

    return float4(depthFlux, normalMomentumFlux, tangentMomentumFlux, enthalpyFlux);
}

float evaluateDynamicViscosityPascalSeconds(GpuMaterialParameters material, float temperatureKelvin) {
    const uint rheologyModel = uint(material.rheologyParameters.x + 0.5);
    if (rheologyModel == 1u) {
        const float clampedTemperature = max(temperatureKelvin, material.rheologyParameters.w + 120.0);
        const float log10Viscosity = clamp(
            material.rheologyParameters.y + material.rheologyParameters.z / (clampedTemperature - material.rheologyParameters.w),
            -3.0,
            12.0
        );
        return exp(log10Viscosity * 2.302585093);
    }
    if (rheologyModel == 0u) {
        return max(material.rheologyParameters.y, 1.0e-6);
    }
    if (rheologyModel == 2u) {
        return max(material.rheologyParameters.y, 0.1);
    }
    return 1.0e12;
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
    const SurfaceCellState eastNeighbor = surfaceStatesInput[computeCellFlatIndex(domainIndex, eastIndex + 1u, northIndex)];
    const SurfaceCellState westNeighbor = surfaceStatesInput[computeCellFlatIndex(domainIndex, eastIndex + 511u, northIndex)];
    const SurfaceCellState northNeighbor = surfaceStatesInput[computeCellFlatIndex(domainIndex, eastIndex, northIndex + 1u)];
    const SurfaceCellState southNeighbor = surfaceStatesInput[computeCellFlatIndex(domainIndex, eastIndex, northIndex + 511u)];

    const uint materialIndex = min(uint(centerState.substrateAndMaterial.y + 0.5), 127u);
    const GpuMaterialParameters material = materialTable[materialIndex];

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
    const float updatedEnthalpy = centerState.enthalpyAndRates.x + stepSeconds * enthalpyRate;
    const float rawUpdatedTemperature = updatedEnthalpy / updatedDepth;
    const float updatedTemperature = clamp(
        rawUpdatedTemperature,
        material.dragAndTemperatureBounds.z,
        material.dragAndTemperatureBounds.w
    );
    const float conservedEnthalpy =
        (updatedTemperature == rawUpdatedTemperature) ? updatedEnthalpy : (updatedDepth * updatedTemperature);
    const float temperatureRate = (updatedTemperature - centerState.depthMomentumTemperature.w) / max(stepSeconds, 1.0e-5);

    float updatedMomentumEast = centerState.depthMomentumTemperature.y + stepSeconds * momentumEastRate;
    float updatedMomentumNorth = centerState.depthMomentumTemperature.z + stepSeconds * momentumNorthRate;

    const float viscosity = evaluateDynamicViscosityPascalSeconds(material, updatedTemperature);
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

    SurfaceCellState outputState;
    outputState.depthMomentumTemperature = float4(updatedDepth, updatedMomentumEast, updatedMomentumNorth, updatedTemperature);
    outputState.enthalpyAndRates = float4(conservedEnthalpy, depthRate, temperatureRate, centerState.enthalpyAndRates.w);
    outputState.substrateAndMaterial = centerState.substrateAndMaterial;
    surfaceStatesOutput[centerIndex] = outputState;
}
