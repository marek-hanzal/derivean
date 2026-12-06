struct GlobeVertexUniforms {
    float4x4 viewProjectionMatrix;
    float4 globeParameters;          // x = globeRadius, y = referenceDepthMeters, z = radialReliefScale, w = landedCellIndexFloat
    float4 surfaceAnchorEastAndMode; // xyz = anchor east ECEF, w = isSurfaceHorizonMode [0/1]
    float4 surfaceAnchorUpAndRadius; // xyz = anchor up ECEF, w = planetRadiusMeters
    float4 surfaceAnchorNorthAndBias;// xyz = anchor north ECEF, w = horizonRadialBiasMeters
};

struct PlanetGlobeVertex {
    float4 directionAndCoordinateU;
    float4 normalAndCellIndexBits;
};

struct PlanetCellState {
    float4 depthAndMomentum;
    float4 thermalAndRates;
    float4 substrateAndMaterial;
    float4 radiativeBudget;
    float4 doubleSingleLow;
    float4 interiorThermalState;
    float4 interiorEnergyLedger;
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
    float materialTableIndex : TEXCOORD3;
    float ambientOcclusionFactor : TEXCOORD4;
    float2 cellCoordinate : TEXCOORD5;
};

[shader("vertex")]
VertexOutput vsMain(uint vertexIdentifier : SV_VertexID) {
    const bool isSurfaceHorizonMode = (uniforms.surfaceAnchorEastAndMode.w > 0.5);
    if (isSurfaceHorizonMode) {
        // 1-to-4 midpoint subdivision per SCVT fan triangle projected onto the exact sphere reduces
        // chord sag by 4x (~125 m -> ~31 m) while preserving bit-identical shared edge midpoints.
        const uint subTriangleVertex = vertexIdentifier % 12u;
        const uint baseTriangleVertex = (vertexIdentifier / 12u) * 3u;
        const PlanetGlobeVertex v0 = globeVertices[baseTriangleVertex + 0u];
        const float3 anchorUp = uniforms.surfaceAnchorUpAndRadius.xyz;

        // Fast horizon cull: v0 is always the SCVT cell center; cells >31 deg (>3500 km) away
        // are far past the true planetary horizon even at maximum 50 km Fly altitude.
        if (dot(v0.directionAndCoordinateU.xyz, anchorUp) < 0.85) {
            VertexOutput culled;
            culled.clipPosition = float4(0.0, 0.0, 0.0, 0.0);
            culled.normalDirection = float3(0.0, 1.0, 0.0);
            culled.temperatureKelvin = 0.0;
            culled.elevationOffsetMeters = 0.0;
            culled.materialTableIndex = 0.0;
            culled.ambientOcclusionFactor = 1.0;
            culled.cellCoordinate = float2(0.0, 0.0);
            return culled;
        }

        const PlanetGlobeVertex v1 = globeVertices[baseTriangleVertex + 1u];
        const PlanetGlobeVertex v2 = globeVertices[baseTriangleVertex + 2u];
        const float3 d0 = v0.directionAndCoordinateU.xyz;
        const float3 d1 = v1.directionAndCoordinateU.xyz;
        const float3 d2 = v2.directionAndCoordinateU.xyz;

        float3 unitDirection = d0;
        if (subTriangleVertex == 0u) {
            unitDirection = d0;
        } else if (subTriangleVertex == 1u || subTriangleVertex == 3u || subTriangleVertex == 9u) {
            unitDirection = normalize(0.5 * d0 + 0.5 * d1);
        } else if (subTriangleVertex == 2u || subTriangleVertex == 6u || subTriangleVertex == 11u) {
            unitDirection = normalize(0.5 * d0 + 0.5 * d2);
        } else if (subTriangleVertex == 4u) {
            unitDirection = d1;
        } else if (subTriangleVertex == 5u || subTriangleVertex == 7u || subTriangleVertex == 10u) {
            unitDirection = normalize(0.5 * d1 + 0.5 * d2);
        } else {
            unitDirection = d2;
        }

        const uint cellIndex = asuint(v0.normalAndCellIndexBits.w);
        const PlanetCellState cellState = planetCellStates[cellIndex];
        const float depthMeters = max(cellState.depthAndMomentum.x, 1.0e-3);
        const float elevationOffset =
            cellState.substrateAndMaterial.x + depthMeters - uniforms.globeParameters.y;

        const float3 anchorEast = uniforms.surfaceAnchorEastAndMode.xyz;
        const float3 anchorNorth = uniforms.surfaceAnchorNorthAndBias.xyz;
        const float planetRadiusMeters = uniforms.surfaceAnchorUpAndRadius.w;
        const float totalElevationMeters = elevationOffset + uniforms.surfaceAnchorNorthAndBias.w;

        // Exact cancellation-free transform from 1:1 ECEF sphere to local ENU (+X=East, +Y=Up, +Z=-North).
        const float pEast = dot(unitDirection, anchorEast);
        const float pNorth = dot(unitDirection, anchorNorth);
        const float pUp = dot(unitDirection, anchorUp);
        const float radialDropFactor =
            (pUp >= 0.0) ? (-(pEast * pEast + pNorth * pNorth) / (1.0 + pUp)) : (pUp - 1.0);
        const float fullRadiusMeters = planetRadiusMeters + totalElevationMeters;
        const float3 localPosition = float3(
            fullRadiusMeters * pEast,
            planetRadiusMeters * radialDropFactor + totalElevationMeters * pUp,
            -fullRadiusMeters * pNorth
        );

        VertexOutput output;
        output.clipPosition = mul(uniforms.viewProjectionMatrix, float4(localPosition, 1.0));
        output.normalDirection = float3(pEast, pUp, -pNorth);
        output.temperatureKelvin = cellState.thermalAndRates.y;
        output.elevationOffsetMeters = elevationOffset;
        output.materialTableIndex = cellState.substrateAndMaterial.z;
        output.ambientOcclusionFactor = 1.0;
        output.cellCoordinate = float2(localPosition.x, -localPosition.z);
        return output;
    }

    const PlanetGlobeVertex sourceVertex = globeVertices[vertexIdentifier];
    const uint cellIndex = asuint(sourceVertex.normalAndCellIndexBits.w);
    const PlanetCellState cellState = planetCellStates[cellIndex];

    const float depthMeters = max(cellState.depthAndMomentum.x, 1.0e-3);
    const float elevationOffset =
        cellState.substrateAndMaterial.x + depthMeters - uniforms.globeParameters.y;
    const float temperatureKelvin = cellState.thermalAndRates.y;

    const bool isLandedCell = (cellIndex == uint(uniforms.globeParameters.w + 0.5));
    const float renderRadius =
        uniforms.globeParameters.x + elevationOffset * uniforms.globeParameters.z + (isLandedCell ? 0.05 : 0.0);

    VertexOutput output;
    output.clipPosition = mul(uniforms.viewProjectionMatrix, float4(sourceVertex.directionAndCoordinateU.xyz * renderRadius, 1.0));
    output.normalDirection = sourceVertex.normalAndCellIndexBits.xyz;
    output.temperatureKelvin = temperatureKelvin;
    output.elevationOffsetMeters = elevationOffset;
    output.materialTableIndex = cellState.substrateAndMaterial.z;
    output.ambientOcclusionFactor = isLandedCell ? 1.35 : 1.0;
    output.cellCoordinate = float2(sourceVertex.directionAndCoordinateU.w, 0.5);
    return output;
}
