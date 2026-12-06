struct PlanetEdgeGeometry {
    uint firstCellIndex;
    uint secondCellIndex;
    float edgeLengthMeters;
    float centerDistanceMeters;
    float4 outwardFirst;
    float4 outwardSecond;
};

struct PlanetCellState {
    float4 depthAndMomentum;      // x = fluidDepth, yzw = momentum (m^2/s)
    float4 thermalAndRates;       // x = depth*T, y = T, z = dh/dt, w = dT/dt
    float4 substrateAndMaterial;  // x = bedrockElevation, y = solidFraction, z = gpuMaterialIndex, w = poreMoisture
    float4 radiativeBudget;       // x = cumulativeRadiatedDepthT, y = outgoingLongwaveFlux, z = incomingShortwave, w = residual
};

struct PlanetEdgeFlux {
    float4 scalarAndNormalFluxes; // x = volumeFlux, y = enthalpyFlux, z = netNormalFirst, w = netNormalSecond
    float4 tangentialFlux;        // xyz = upwind tangential momentum flux
};

struct EdgeFluxUniforms {
    uint edgeCount;
    float gravityMetersPerSecondSquared;
    uint reservedPadding0;
    uint reservedPadding1;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<EdgeFluxUniforms> uniforms : register(b0, space2);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t0, space0);
StructuredBuffer<PlanetCellState> planetCellStates : register(t1, space0);
RWStructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes : register(u0, space1);
#else
ConstantBuffer<EdgeFluxUniforms> uniforms;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellState> planetCellStates;
RWStructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes;
#endif

// Material-agnostic SCVT continuum edge flux with Audusse et al. (2004) well-balanced hydrostatic
// reconstruction over bedrock topography and LeVeque (2002) Local Lax-Friedrichs (Rusanov) flux.
[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint edgeIndex = dispatchThreadIdentifier.x;
    if (edgeIndex >= uniforms.edgeCount) {
        return;
    }

    const PlanetEdgeGeometry edge = planetEdges[edgeIndex];
    const PlanetCellState firstState = planetCellStates[edge.firstCellIndex];
    const PlanetCellState secondState = planetCellStates[edge.secondCellIndex];

    const float gravity = uniforms.gravityMetersPerSecondSquared;
    const float halfGravity = 0.5 * gravity;

    const float firstDepth = max(firstState.depthAndMomentum.x, 1.0e-3);
    const float secondDepth = max(secondState.depthAndMomentum.x, 1.0e-3);
    const float firstBedrock = firstState.substrateAndMaterial.x;
    const float secondBedrock = secondState.substrateAndMaterial.x;

    const float interfaceBedrock = max(firstBedrock, secondBedrock);
    const float firstReconstructedDepth = max(0.0, firstDepth + firstBedrock - interfaceBedrock);
    const float secondReconstructedDepth = max(0.0, secondDepth + secondBedrock - interfaceBedrock);

    const float3 firstVelocity = firstState.depthAndMomentum.yzw / firstDepth;
    const float3 secondVelocity = secondState.depthAndMomentum.yzw / secondDepth;

    const float3 firstTangent = edge.outwardFirst.xyz;
    const float3 secondTangent = edge.outwardSecond.xyz;

    const float firstNormalVelocity = dot(firstVelocity, firstTangent);
    const float secondNormalVelocity = -dot(secondVelocity, secondTangent);

    const float rusanovWaveSpeed = max(
        abs(firstNormalVelocity) + sqrt(gravity * firstReconstructedDepth),
        abs(secondNormalVelocity) + sqrt(gravity * secondReconstructedDepth)
    );

    const float firstNormalFlux = firstReconstructedDepth * firstNormalVelocity;
    const float secondNormalFlux = secondReconstructedDepth * secondNormalVelocity;
    const float volumeFlux =
        edge.edgeLengthMeters *
        (0.5 * (firstNormalFlux + secondNormalFlux) -
         0.5 * rusanovWaveSpeed * (secondReconstructedDepth - firstReconstructedDepth));

    const bool flowFirstToSecond = (volumeFlux >= 0.0);
    const float upwindTemperature = flowFirstToSecond ? firstState.thermalAndRates.y : secondState.thermalAndRates.y;
    const float enthalpyFlux = volumeFlux * upwindTemperature;

    const float firstPressure = halfGravity * firstReconstructedDepth * firstReconstructedDepth;
    const float secondPressure = halfGravity * secondReconstructedDepth * secondReconstructedDepth;
    const float normalMomentumFlux =
        0.5 * (firstNormalFlux * firstNormalVelocity + firstPressure +
               secondNormalFlux * secondNormalVelocity + secondPressure) -
        0.5 * rusanovWaveSpeed * (secondNormalFlux - firstNormalFlux);

    const float netNormalFirst = (normalMomentumFlux - firstPressure) * edge.edgeLengthMeters;
    const float netNormalSecond = (normalMomentumFlux - secondPressure) * edge.edgeLengthMeters;

    const float3 upwindTangential = flowFirstToSecond
        ? (firstVelocity - firstTangent * firstNormalVelocity)
        : (secondVelocity + secondTangent * secondNormalVelocity);

    PlanetEdgeFlux outputFlux;
    outputFlux.scalarAndNormalFluxes = float4(volumeFlux, enthalpyFlux, netNormalFirst, netNormalSecond);
    outputFlux.tangentialFlux = float4(upwindTangential * volumeFlux, 0.0);
    planetEdgeFluxes[edgeIndex] = outputFlux;
}
