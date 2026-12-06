struct GlobeVertexUniforms {
    float4x4 viewProjectionMatrix;
    float4 globeParameters; // x = globeRadius, y = referenceDepthMeters, z = radialReliefScale, w = landedCellIndexFloat
};

struct PlanetGlobeVertex {
    float4 directionAndCoordinateU;
    float4 normalAndCellIndexBits; // xyz = normal, w = asfloat(cellIndex)
};

struct PlanetCellState {
    float4 depthAndMomentum;
    float4 thermalAndRates;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<GlobeVertexUniforms> uniforms : register(b0, space1);
StructuredBuffer<PlanetGlobeVertex> globeVertices : register(t0, space0);
StructuredBuffer<PlanetCellState> planetCellStates : register(t1, space0);
#else
ConstantBuffer<GlobeVertexUniforms> uniforms;
StructuredBuffer<PlanetGlobeVertex> globeVertices;
StructuredBuffer<PlanetCellState> planetCellStates;
#endif

struct VertexOutput {
    float4 clipPosition : SV_Position;
    float3 normalDirection : TEXCOORD0;
    float temperatureKelvin : TEXCOORD1;
    float elevationOffsetMeters : TEXCOORD2;
    float flowSpeedMetersPerSecond : TEXCOORD3;
    float ambientOcclusionFactor : TEXCOORD4;
    float2 cellCoordinate : TEXCOORD5;
};

[shader("vertex")]
VertexOutput vsMain(uint vertexIdentifier : SV_VertexID) {
    const PlanetGlobeVertex sourceVertex = globeVertices[vertexIdentifier];
    const uint cellIndex = asuint(sourceVertex.normalAndCellIndexBits.w);
    const PlanetCellState cellState = planetCellStates[cellIndex];

    const float depthMeters = max(cellState.depthAndMomentum.x, 1.0);
    const float elevationOffset = depthMeters - uniforms.globeParameters.y;
    const float temperatureKelvin = cellState.thermalAndRates.y;
    const float flowSpeed = length(cellState.depthAndMomentum.yzw) / depthMeters;

    const bool isLandedCell = (cellIndex == uint(uniforms.globeParameters.w + 0.5));
    const float renderRadius =
        uniforms.globeParameters.x + elevationOffset * uniforms.globeParameters.z + (isLandedCell ? 0.05 : 0.0);

    VertexOutput output;
    output.clipPosition = mul(uniforms.viewProjectionMatrix, float4(sourceVertex.directionAndCoordinateU.xyz * renderRadius, 1.0));
    output.normalDirection = sourceVertex.normalAndCellIndexBits.xyz;
    output.temperatureKelvin = temperatureKelvin;
    output.elevationOffsetMeters = elevationOffset;
    output.flowSpeedMetersPerSecond = flowSpeed;
    output.ambientOcclusionFactor = isLandedCell ? 1.35 : 1.0;
    output.cellCoordinate = float2(sourceVertex.directionAndCoordinateU.w, 0.5);
    return output;
}
