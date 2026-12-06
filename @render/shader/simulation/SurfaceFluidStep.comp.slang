struct SurfaceCellState {
    float4 depthMomentumTemperature; // x = depth, y = momentumEast, z = momentumNorth, w = temperatureKelvin
    float4 enthalpyRatesPhase;       // x = depth*T, y = dh/dt, z = dT/dt, w = materialPhaseFraction
};

struct SurfaceStepUniforms {
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 domainStepDeltaSeconds; // Per-domain CFL-matched step delta (Domain 0 substeps independently)
    float4 physicsParameters;      // x = gravity, y = turbulentDragCoefficient, z = inverseReferenceDensity, w = reserved
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceStepUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStatesInput : register(t0, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput : register(u0, space1);
#else
ConstantBuffer<SurfaceStepUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStatesInput;
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

uint computeCellFlatIndex(uint domainIndex, uint eastIndex, uint northIndex) {
    return domainIndex * kCellsPerDomain + (northIndex & 511u) * kDomainDimension + (eastIndex & 511u);
}

// Conservative Rusanov numerical flux across a cell interface (LeVeque 2002).
float4 computeInterfaceFlux(
    SurfaceCellState leftState,
    SurfaceCellState rightState,
    bool interfaceAlongEast,
    float gravity
) {
    const float halfGravity = 0.5 * gravity;
    const float leftDepth = max(leftState.depthMomentumTemperature.x, 0.05);
    const float rightDepth = max(rightState.depthMomentumTemperature.x, 0.05);

    const float leftVelocityNormal =
        (interfaceAlongEast ? leftState.depthMomentumTemperature.y : leftState.depthMomentumTemperature.z) / leftDepth;
    const float rightVelocityNormal =
        (interfaceAlongEast ? rightState.depthMomentumTemperature.y : rightState.depthMomentumTemperature.z) / rightDepth;
    const float leftVelocityTangent =
        (interfaceAlongEast ? leftState.depthMomentumTemperature.z : leftState.depthMomentumTemperature.y) / leftDepth;
    const float rightVelocityTangent =
        (interfaceAlongEast ? rightState.depthMomentumTemperature.z : rightState.depthMomentumTemperature.y) / rightDepth;

    const float waveSpeed = max(
        abs(leftVelocityNormal) + sqrt(gravity * leftDepth),
        abs(rightVelocityNormal) + sqrt(gravity * rightDepth)
    );

    const float leftFlux = leftDepth * leftVelocityNormal;
    const float rightFlux = rightDepth * rightVelocityNormal;
    const float depthFlux = 0.5 * (leftFlux + rightFlux) - 0.5 * waveSpeed * (rightDepth - leftDepth);

    const bool flowPositive = (depthFlux >= 0.0);
    const float upwindTemperature = flowPositive ? leftState.depthMomentumTemperature.w : rightState.depthMomentumTemperature.w;
    const float enthalpyFlux = depthFlux * upwindTemperature;

    const float normalMomentumFlux =
        0.5 * (leftFlux * leftVelocityNormal + halfGravity * leftDepth * leftDepth +
               rightFlux * rightVelocityNormal + halfGravity * rightDepth * rightDepth) -
        0.5 * waveSpeed * (rightFlux - leftFlux);
    const float tangentMomentumFlux = depthFlux * (flowPositive ? leftVelocityTangent : rightVelocityTangent);

    return float4(depthFlux, normalMomentumFlux, tangentMomentumFlux, enthalpyFlux);
}

// Vogel-Fulcher-Tammann silicate melt viscosity model (Giordano, Russell & Dingwell 2008).
float computeSilicateMeltViscosityPascalSeconds(float temperatureKelvin) {
    const float clampedTemperature = max(temperatureKelvin, 700.0);
    const float log10Viscosity = clamp(-4.55 + 5200.0 / (clampedTemperature - 580.0), -3.0, 12.0);
    return exp(log10Viscosity * 2.302585093);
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

    const float4 fluxEast = computeInterfaceFlux(centerState, eastNeighbor, true, gravity);
    const float4 fluxWest = computeInterfaceFlux(westNeighbor, centerState, true, gravity);
    const float4 fluxNorth = computeInterfaceFlux(centerState, northNeighbor, false, gravity);
    const float4 fluxSouth = computeInterfaceFlux(southNeighbor, centerState, false, gravity);

    const float depthRate = ((fluxWest.x - fluxEast.x) + (fluxSouth.x - fluxNorth.x)) * inverseSpacing;
    const float momentumEastRate = ((fluxWest.y - fluxEast.y) + (fluxSouth.z - fluxNorth.z)) * inverseSpacing;
    const float momentumNorthRate = ((fluxWest.z - fluxEast.z) + (fluxSouth.y - fluxNorth.y)) * inverseSpacing;
    const float enthalpyRate = ((fluxWest.w - fluxEast.w) + (fluxSouth.w - fluxNorth.w)) * inverseSpacing;

    const float minimumDepth = max(0.05, referenceDepthMeters * 0.15);
    const float updatedDepth = max(minimumDepth, centerState.depthMomentumTemperature.x + stepSeconds * depthRate);
    const float updatedEnthalpy = centerState.enthalpyRatesPhase.x + stepSeconds * enthalpyRate;
    const float updatedTemperature = clamp(updatedEnthalpy / updatedDepth, 1500.0, 2900.0);
    const float temperatureRate = (updatedTemperature - centerState.depthMomentumTemperature.w) / max(stepSeconds, 1.0e-5);

    float updatedMomentumEast = centerState.depthMomentumTemperature.y + stepSeconds * momentumEastRate;
    float updatedMomentumNorth = centerState.depthMomentumTemperature.z + stepSeconds * momentumNorthRate;

    const float viscosity = computeSilicateMeltViscosityPascalSeconds(updatedTemperature);
    const float kinematicViscosity = viscosity * uniforms.physicsParameters.z;
    const float inverseDepth = 1.0 / updatedDepth;
    const float flowSpeed = sqrt(updatedMomentumEast * updatedMomentumEast + updatedMomentumNorth * updatedMomentumNorth) * inverseDepth;
    const float molecularDrag = 3.0 * kinematicViscosity * inverseDepth * inverseDepth;
    const float turbulentDrag = uniforms.physicsParameters.y * flowSpeed * inverseDepth;
    const float dampingScale = 1.0 / (1.0 + stepSeconds * (molecularDrag + turbulentDrag));

    updatedMomentumEast *= dampingScale;
    updatedMomentumNorth *= dampingScale;

    SurfaceCellState outputState;
    outputState.depthMomentumTemperature = float4(updatedDepth, updatedMomentumEast, updatedMomentumNorth, updatedTemperature);
    outputState.enthalpyRatesPhase = float4(updatedDepth * updatedTemperature, depthRate, temperatureRate, centerState.enthalpyRatesPhase.w);
    surfaceStatesOutput[centerIndex] = outputState;
}
