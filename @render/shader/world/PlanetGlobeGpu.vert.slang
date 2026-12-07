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
    float smoothSurfaceFactor : TEXCOORD6;
    float3 surfaceLocalPosition : TEXCOORD7;
};

// Exact closed-form integer barycentric subdivision for arbitrary N >= 1 (N * N CCW sub-triangles per Delaunay triangle).
// Shared triangle edges evaluate identical integer ratios (iu/N, iv/N, iw/N) on both incident triangles (zero cracks, #107, #108).
void decodeBarycentricSubdivisionVertex(
    uint subVertexIndex,
    uint subdivN,
    out uint iuOut,
    out uint ivOut
) {
    if (subdivN <= 1u) {
        iuOut = (subVertexIndex == 1u) ? 1u : 0u;
        ivOut = (subVertexIndex == 2u) ? 1u : 0u;
        return;
    }
    const uint subTriIdx = subVertexIndex / 3u;
    const uint corner = subVertexIndex - subTriIdx * 3u;
    const uint totalSubTris = subdivN * subdivN;
    const uint rev = (totalSubTris - 1u) - min(subTriIdx, totalSubTris - 1u);
    uint k = uint(floor(sqrt(float(rev) + 0.25)));
    if ((k + 1u) * (k + 1u) <= rev) {
        k += 1u;
    }
    if (k * k > rev) {
        k -= 1u;
    }
    const uint row = (subdivN - 1u) - k;
    const uint rowStart = row * (2u * subdivN - row);
    const uint offsetInRow = subTriIdx - rowStart;
    const uint col = offsetInRow >> 1u;
    const bool isInverted = (offsetInRow & 1u) != 0u;
    if (!isInverted) {
        // Upward CCW sub-triangle: (col, row), (col + 1, row), (col, row + 1)
        iuOut = col + ((corner == 1u) ? 1u : 0u);
        ivOut = row + ((corner == 2u) ? 1u : 0u);
    } else {
        // Inverted CCW sub-triangle: (col + 1, row), (col + 1, row + 1), (col, row + 1)
        iuOut = col + ((corner == 2u) ? 0u : 1u);
        ivOut = row + ((corner == 0u) ? 0u : 1u);
    }
}

[shader("vertex")]
VertexOutput vsMain(uint vertexIdentifier : SV_VertexID) {
    const float horizonSubdivMode = uniforms.surfaceAnchorEastAndMode.w;
    const bool isSurfaceHorizonMode = (horizonSubdivMode > 0.5);
    if (isSurfaceHorizonMode) {
        // Adaptive watertight dual Delaunay planet sphere: 2304x (N=48, <=0.13 m chord sag) in the near collar
        // around D3, 16x (N=4) in mid-field Tier 0, 4x (N=2) at 60-400 km, and 1x full 360-degree sphere (>400 km, #107, #108).
        const uint subdivN = max(uint(round(sqrt(max(horizonSubdivMode, 1.0)))), 1u);
        const uint verticesPerBaseTriangle = 3u * subdivN * subdivN;
        const uint subTriangleVertex = vertexIdentifier % verticesPerBaseTriangle;
        const uint baseTriangleVertex = (vertexIdentifier / verticesPerBaseTriangle) * 3u;
        uint iu = 0u;
        uint iv = 0u;
        decodeBarycentricSubdivisionVertex(subTriangleVertex, subdivN, iu, iv);

        const PlanetGlobeVertex v0 = globeVertices[baseTriangleVertex + 0u];
        const PlanetGlobeVertex v1 = globeVertices[baseTriangleVertex + 1u];
        const PlanetGlobeVertex v2 = globeVertices[baseTriangleVertex + 2u];

        const uint iw = subdivN - iu - iv;
        const float invN = 1.0 / float(subdivN);
        const float w0 = float(iw) * invN;
        const float w1 = float(iu) * invN;
        const float w2 = float(iv) * invN;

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

        // Zero-facet topographic slope normal perturbation from real Delaunay vertex relief (#108):
        // vanishes identically on flat spheres (pure smooth unitDirection) while shading distant mountain slopes.
        const float3 e10 = d1 - d0;
        const float3 e20 = d2 - d0;
        const float3 flatTriNormal = normalize(cross(e10, e20));
        const float3 slopedTriNormal = normalize(cross(
            planetRadiusMeters * e10 + (elev1 - elev0) * flatTriNormal,
            planetRadiusMeters * e20 + (elev2 - elev0) * flatTriNormal
        ));
        const float3 smoothSlopedEcef = normalize(unitDirection + (slopedTriNormal - flatTriNormal));
        const float3 localNormal = normalize(float3(
            dot(smoothSlopedEcef, anchorEast),
            dot(smoothSlopedEcef, anchorUp),
            -dot(smoothSlopedEcef, anchorNorth)
        ));

        VertexOutput output;
        output.clipPosition = mul(uniforms.viewProjectionMatrix, float4(localPosition, 1.0));
        output.normalDirection = localNormal;
        // Carry specific enthalpy for per-pixel phase equilibration across hotspot/crust boundaries (#107).
        output.temperatureKelvin = specificEnthalpy;
        output.elevationOffsetMeters = elevationOffset;
        output.materialTableIndex = uniforms.globeParameters.w;
        output.ambientOcclusionFactor = 1.0;
        output.cellCoordinate = float2(localPosition.x, -localPosition.z);
        output.smoothSurfaceFactor = 1.0;
        output.surfaceLocalPosition = localPosition;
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
    const float scaledRelief = clamp(elevationOffset * uniforms.globeParameters.z, -0.55, 0.75);
    const float renderRadius =
        uniforms.globeParameters.x + scaledRelief + (isLandedCell ? 0.05 : 0.0);

    VertexOutput output;
    output.clipPosition = mul(uniforms.viewProjectionMatrix, float4(sourceVertex.directionAndCoordinateU.xyz * renderRadius, 1.0));
    output.normalDirection = sourceVertex.normalAndCellIndexBits.xyz;
    output.temperatureKelvin = temperatureKelvin;
    output.elevationOffsetMeters = elevationOffset;
    output.materialTableIndex = cellState.substrateAndMaterial.z;
    output.ambientOcclusionFactor = isLandedCell ? 1.35 : 1.0;
    output.cellCoordinate = float2(sourceVertex.directionAndCoordinateU.w, 0.5);
    output.smoothSurfaceFactor = 0.0;
    output.surfaceLocalPosition = sourceVertex.directionAndCoordinateU.xyz * renderRadius;
    return output;
}
