struct GlobeVertexUniforms {
    float4x4 viewProjectionMatrix;
    float4 globeParameters;          // x = globeRadius, y = referenceDepthMeters, z = radialReliefScale, w = landedCellIndex (orbital) or primaryThermoMatIndex (horizon)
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

// 1-to-16 barycentric subdivision grid (10 upward + 6 downward CCW sub-triangles = 48 vertices)
// storing integer (iu, iv) in [0..4] with iw = 4 - iu - iv so shared edges evaluate bit-identically (#107).
static const uint2 kSubdivision16Grid[48] = {
    // Upward row j = 0
    uint2(0u, 0u), uint2(1u, 0u), uint2(0u, 1u),
    uint2(1u, 0u), uint2(2u, 0u), uint2(1u, 1u),
    uint2(2u, 0u), uint2(3u, 0u), uint2(2u, 1u),
    uint2(3u, 0u), uint2(4u, 0u), uint2(3u, 1u),
    // Upward row j = 1
    uint2(0u, 1u), uint2(1u, 1u), uint2(0u, 2u),
    uint2(1u, 1u), uint2(2u, 1u), uint2(1u, 2u),
    uint2(2u, 1u), uint2(3u, 1u), uint2(2u, 2u),
    // Upward row j = 2
    uint2(0u, 2u), uint2(1u, 2u), uint2(0u, 3u),
    uint2(1u, 2u), uint2(2u, 2u), uint2(1u, 3u),
    // Upward row j = 3
    uint2(0u, 3u), uint2(1u, 3u), uint2(0u, 4u),
    // Downward row j = 0
    uint2(1u, 0u), uint2(1u, 1u), uint2(0u, 1u),
    uint2(2u, 0u), uint2(2u, 1u), uint2(1u, 1u),
    uint2(3u, 0u), uint2(3u, 1u), uint2(2u, 1u),
    // Downward row j = 1
    uint2(1u, 1u), uint2(1u, 2u), uint2(0u, 2u),
    uint2(2u, 1u), uint2(2u, 2u), uint2(1u, 2u),
    // Downward row j = 2
    uint2(1u, 2u), uint2(1u, 3u), uint2(0u, 3u),
};

[shader("vertex")]
VertexOutput vsMain(uint vertexIdentifier : SV_VertexID) {
    const bool isSurfaceHorizonMode = (uniforms.surfaceAnchorEastAndMode.w > 0.5);
    if (isSurfaceHorizonMode) {
        // Watertight 1-to-16 subdivided dual Delaunay spherical cap: every shared edge between adjacent
        // SCVT triangles shares bit-identical endpoints, weights, elevation, and enthalpy — zero cracks
        // or holes below the horizon while preserving continuous live relief and ~15 m chord sag (#107).
        const uint subTriangleVertex = vertexIdentifier % 48u;
        const uint baseTriangleVertex = (vertexIdentifier / 48u) * 3u;
        const PlanetGlobeVertex v0 = globeVertices[baseTriangleVertex + 0u];
        const PlanetGlobeVertex v1 = globeVertices[baseTriangleVertex + 1u];
        const PlanetGlobeVertex v2 = globeVertices[baseTriangleVertex + 2u];

        const uint2 gridCoord = kSubdivision16Grid[subTriangleVertex];
        const uint iu = gridCoord.x;
        const uint iv = gridCoord.y;
        const uint iw = 4u - iu - iv;
        const float w0 = float(iw) * 0.25;
        const float w1 = float(iu) * 0.25;
        const float w2 = float(iv) * 0.25;

        const float3 d0 = v0.directionAndCoordinateU.xyz;
        const float3 d1 = v1.directionAndCoordinateU.xyz;
        const float3 d2 = v2.directionAndCoordinateU.xyz;
        float3 weightedDirection = float3(0.0, 0.0, 0.0);
        if (iw > 0u) weightedDirection += w0 * d0;
        if (iu > 0u) weightedDirection += w1 * d1;
        if (iv > 0u) weightedDirection += w2 * d2;
        const float3 unitDirection = normalize(weightedDirection);

        const uint cellIndex0 = asuint(v0.normalAndCellIndexBits.w);
        const uint cellIndex1 = asuint(v1.normalAndCellIndexBits.w);
        const uint cellIndex2 = asuint(v2.normalAndCellIndexBits.w);
        const PlanetCellState s0 = planetCellStates[cellIndex0];
        const PlanetCellState s1 = planetCellStates[cellIndex1];
        const PlanetCellState s2 = planetCellStates[cellIndex2];

        const float refDepth = uniforms.globeParameters.y;
        const float h0 = max(s0.depthAndMomentum.x, 1.0e-3);
        const float h1 = max(s1.depthAndMomentum.x, 1.0e-3);
        const float h2 = max(s2.depthAndMomentum.x, 1.0e-3);
        const float elev0 = s0.substrateAndMaterial.x + h0 - refDepth;
        const float elev1 = s1.substrateAndMaterial.x + h1 - refDepth;
        const float elev2 = s2.substrateAndMaterial.x + h2 - refDepth;

        float elevationOffset = 0.0;
        float interpDepth = 0.0;
        float interpDepthEnthalpy = 0.0;
        if (iw > 0u) {
            elevationOffset += w0 * elev0;
            interpDepth += w0 * h0;
            interpDepthEnthalpy += w0 * (s0.thermalAndRates.x + s0.doubleSingleLow.x);
        }
        if (iu > 0u) {
            elevationOffset += w1 * elev1;
            interpDepth += w1 * h1;
            interpDepthEnthalpy += w1 * (s1.thermalAndRates.x + s1.doubleSingleLow.x);
        }
        if (iv > 0u) {
            elevationOffset += w2 * elev2;
            interpDepth += w2 * h2;
            interpDepthEnthalpy += w2 * (s2.thermalAndRates.x + s2.doubleSingleLow.x);
        }
        const float specificEnthalpy = interpDepthEnthalpy / max(interpDepth, 1.0e-3);

        const float3 anchorEast = uniforms.surfaceAnchorEastAndMode.xyz;
        const float3 anchorUp = uniforms.surfaceAnchorUpAndRadius.xyz;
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
        // Carry specific enthalpy for per-pixel phase equilibration across hotspot/crust boundaries (#107).
        output.temperatureKelvin = specificEnthalpy;
        output.elevationOffsetMeters = elevationOffset;
        output.materialTableIndex = uniforms.globeParameters.w;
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
