#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceAttributeUnpacking.slang"
#include "planet-surface/SurfaceRoofTopology.slang"
#include "world/PhysicalBlackbodyCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ByteAddressBuffer surfaceGeometry : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<float4> surfaceGeometry;
#endif

float4 loadSurfaceGeometryWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return surfaceGeometry.Load<float4>(wordIndex * 16u);
#else
    return surfaceGeometry[wordIndex];
#endif
}

float loadPackedScalar(uint baseWordIndex, uint scalarIndex) {
    return loadSurfaceGeometryWord(baseWordIndex + scalarIndex / 4u)[scalarIndex % 4u];
}

void resolveSurfaceRecordAndEdgeFlags(uint baseOffsetWords, uint instanceIdentifier, uint recordStrideWords,
                                      bool useIndirectionTable, out uint recordWordOut, out uint encodedEdgeFlagsOut,
                                      out bool hasOverrideEdgeFlagsOut) {
    if (useIndirectionTable) {
        const float4 packedPair = loadSurfaceGeometryWord(baseOffsetWords + (instanceIdentifier >> 1u));
        const float2 instanceEntry = (instanceIdentifier & 1u) == 0u ? packedPair.xy : packedPair.zw;
        recordWordOut = asuint(instanceEntry.x) & 0x1FFFFFFFu;
        encodedEdgeFlagsOut = uint(instanceEntry.y + 0.5);
        hasOverrideEdgeFlagsOut = true;
        return;
    }
    recordWordOut = baseOffsetWords + recordStrideWords * instanceIdentifier;
    encodedEdgeFlagsOut = 0u;
    hasOverrideEdgeFlagsOut = false;
}

float3 resolveSurfaceEmissionRadiance(float surfaceTemperatureKelvin) {
    float effectiveTemperatureKelvin = surfaceTemperatureKelvin;
    if (uniforms.ambientMoltenSkinParameters.x > 0.0 && uniforms.ambientMoltenSkinParameters.y > 0.0 &&
        uniforms.ambientMoltenSkinParameters.w > uniforms.ambientMoltenSkinParameters.z &&
        effectiveTemperatureKelvin > uniforms.ambientMoltenSkinParameters.z) {
        const float referenceTemperatureKelvin = uniforms.ambientMoltenSkinParameters.x;
        const float meltGateStartKelvin = uniforms.ambientMoltenSkinParameters.z;
        const float meltGateEndKelvin = uniforms.ambientMoltenSkinParameters.w;
        const float meltWeight = smoothstep(meltGateStartKelvin, max(meltGateEndKelvin, meltGateStartKelvin + 1.0),
                                            effectiveTemperatureKelvin);
        // Release fresh shock-heated impact craters well above the ambient ocean reference so legacy uniform cooling
        // never crushes incandescent bolide melt sheets.
        const float superheatRelease =
            1.0 - smoothstep(referenceTemperatureKelvin + 120.0, referenceTemperatureKelvin + 280.0,
                             effectiveTemperatureKelvin);
        const float skinScale = min(1.0, uniforms.ambientMoltenSkinParameters.y / referenceTemperatureKelvin);
        const float cooledTargetKelvin = effectiveTemperatureKelvin > referenceTemperatureKelvin
            ? (effectiveTemperatureKelvin * skinScale)
            : min(effectiveTemperatureKelvin, uniforms.ambientMoltenSkinParameters.y);
        effectiveTemperatureKelvin = lerp(effectiveTemperatureKelvin, cooledTargetKelvin, meltWeight * superheatRelease);
    }
    return effectiveTemperatureKelvin > 0.0
        ? (computePhysicalBlackbodyLinearColor(effectiveTemperatureKelvin) * referenceSilicateThermalEmissivity)
        : float3(0.0);
}

float4 projectSurfaceClip(float3 point) {
    return mul(uniforms.viewProjection, float4(point - uniforms.eyeMetersAndRadius.xyz, 1.0));
}

float4 projectStitchedSurface(float2 chart, float2 offset, float elevation, float radius, out float3 point) {
    if (all(offset == 0.0)) {
        point = projectElevatedRoof(chart, elevation, radius);
        return projectSurfaceClip(point);
    }
    const float3 first = projectElevatedRoof(chart - offset, elevation, radius);
    const float3 second = projectElevatedRoof(chart + offset, elevation, radius);
    point = 0.5 * (first + second);
    return 0.5 * (projectSurfaceClip(first) + projectSurfaceClip(second));
}

PlanetSurfaceVertexOutput drawHorizontalSurface(float2 grid, float2 coarseChordOffset, int cellsPerChunkSide,
    float4 chunk, float elevation, float surfaceTemperatureKelvin, float3 matteAlbedoRgb, float radius,
    float verticalSign, float roofOcclusion, float liquidWaterFraction, float4 surfaceOpticalChannels,
    float mineralGrainScale) {
    const uint coarseEdges = uint(chunk.w);
    const int2 gridCorner = int2(grid);
    const bool regularCorner = all(float2(gridCorner) == grid);
    const bool stitchSouth = regularCorner && (gridCorner.y & 1) != 0 &&
        ((grid.x == 0 && (coarseEdges & 1u) != 0u) || (grid.x == cellsPerChunkSide && (coarseEdges & 2u) != 0u));
    const bool stitchEast = regularCorner && (gridCorner.x & 1) != 0 &&
        ((grid.y == 0 && (coarseEdges & 4u) != 0u) || (grid.y == cellsPerChunkSide && (coarseEdges & 8u) != 0u));
    const float spacing = chunk.z / float(cellsPerChunkSide);
    const float2 chart = chunk.xy + float2(grid) * spacing;
    const float3 outward = normalize(float3(chart.x / radius, 1.0, chart.y / radius));
    const float2 stitch = (float2(stitchEast ? 1.0 : 0.0, stitchSouth ? 1.0 : 0.0) + coarseChordOffset) * spacing;
    PlanetSurfaceVertexOutput output;
    output.radialNormal = verticalSign * outward;
    float3 point;
    output.clipPosition = projectStitchedSurface(chart, stitch, elevation, radius, point);
    output.surfaceOffsetFromEyeMeters = point - uniforms.eyeMetersAndRadius.xyz;
    output.planetCenteredPosition = point / radius + float3(0.0, 1.0, 0.0);
    output.materialCoordinatesMeters = float3(chart.x,
        elevation - verticalSign * 0.5 / float(uniforms.surfaceGrid.z), chart.y);
    output.matteAlbedoAndOcclusion = float4(matteAlbedoRgb, roofOcclusion);
    output.liquidWaterAndGrainScale = float2(liquidWaterFraction, mineralGrainScale);
    output.surfaceOpticalChannels = surfaceOpticalChannels;
    output.geologicalStructure = float4(1.0, 0.0, asfloat(0x20000000u), asfloat(0x20000000u));
    output.surfaceLayerCoverAndCurvature = float4(0.0, 0.0, 0.0, 0.0);
    output.chunkLayerRegimesAndIce = float4(0.0, 0.0, 0.0, 0.0);
    output.emissionRadianceAndTemperature =
        float4(resolveSurfaceEmissionRadiance(surfaceTemperatureKelvin), surfaceTemperatureKelvin);
    return output;
}

#include "planet-surface/SurfaceHeightfieldVertex.slang"

PlanetSurfaceVertexOutput drawRegionalGap(uint vertexIdentifier, uint instanceIdentifier, int cellsPerChunkSide,
    float radius) {
    const uint record = uniforms.regionalGeometry.x + 3u * instanceIdentifier;
    const float4 chunk = loadSurfaceGeometryWord(record);
    const float4 gap = loadSurfaceGeometryWord(record + 1u);
    const float4 material = loadSurfaceGeometryWord(record + 2u);
    const int2 cell = readSurfaceCellCoordinates(uint(gap.w), cellsPerChunkSide);
    const bool ceiling = vertexIdentifier >= 12u;
    const uint faceVertex = ceiling ? 23u - vertexIdentifier : vertexIdentifier;
    const SurfaceRoofVertex vertex = readSurfaceCellVertex(faceVertex, cell, cellsPerChunkSide, uint(chunk.w) >> 4u);
    const float packedAlbedoWord = ceiling ? material.y : material.x;
    return drawHorizontalSurface(vertex.grid, vertex.coarseChordOffset, cellsPerChunkSide, chunk,
        ceiling ? gap.y : gap.x, unpackSurfaceTemperatureKelvin(gap.z), unpackSurfaceMatteAlbedo(packedAlbedoWord),
        radius, ceiling ? -1.0 : 1.0, material.w, 0.0, unpackSurfaceOpticalChannels(gap.z, packedAlbedoWord),
        unpackSurfaceMineralGrainScale(gap.z));
}

[shader("vertex")]
PlanetSurfaceVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const int cellsPerChunkSide = int(uniforms.localSunAndCellsPerSide.w);
    const float radius = uniforms.eyeMetersAndRadius.w;
    const uint terrainPass = uniforms.surfaceGrid.w & 0xFu;
    const bool useIndirectionTable = (uniforms.surfaceGrid.w & 0x10u) != 0u;
    if (terrainPass == 1u) return drawRegionalGap(vertexIdentifier, instanceIdentifier, cellsPerChunkSide, radius);
    if (terrainPass == 6u) return drawIndexedRegularHeightfield(vertexIdentifier, instanceIdentifier, cellsPerChunkSide, radius, useIndirectionTable);
    if (terrainPass == 5u) return drawContinuousHeightfield(vertexIdentifier, instanceIdentifier, cellsPerChunkSide, radius, useIndirectionTable);
    const uint record = uniforms.regionalGeometry.w + 2u * instanceIdentifier;
    const float4 chunk = loadSurfaceGeometryWord(record);
    const float4 uniformWord = loadSurfaceGeometryWord(record + 1u);
    const float uniformTemperatureKelvin = unpackSurfaceTemperatureKelvin(uniformWord.y);
    const float3 uniformAlbedo = unpackSurfaceMatteAlbedo(uniformWord.z);
    const float uniformWaterFraction = unpackSurfaceLiquidWaterFraction(uniformWord.z);
    const float4 uniformOpticalChannels = unpackSurfaceOpticalChannels(uniformWord.y, uniformWord.z);
    const float uniformGrainScale = unpackSurfaceMineralGrainScale(uniformWord.y);
    if (terrainPass == 4u) {
        const SurfaceRoofVertex vertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, uint(chunk.w) >> 4u);
        return drawHorizontalSurface(vertex.grid, vertex.coarseChordOffset, cellsPerChunkSide, chunk, uniformWord.x,
            uniformTemperatureKelvin, uniformAlbedo, radius, 1.0, 0.0, uniformWaterFraction, uniformOpticalChannels,
            uniformGrainScale);
    }
    const int2 grid = int2(int(vertexIdentifier) % (cellsPerChunkSide + 1),
                           int(vertexIdentifier) / (cellsPerChunkSide + 1));
    return drawHorizontalSurface(float2(grid), float2(0.0), cellsPerChunkSide, chunk, uniformWord.x,
        uniformTemperatureKelvin, uniformAlbedo, radius, 1.0, 0.0, uniformWaterFraction, uniformOpticalChannels,
        uniformGrainScale);
}
