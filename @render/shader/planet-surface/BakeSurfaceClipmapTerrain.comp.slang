// GPU Compute SurfaceLightingClipmap terrain bake: samples the unified 7-ring toroidal ColumnContextClipmap directly
// into heightEmissionOutput (R16G16B16A16_FLOAT: relativeHeightMeters + physical Planck blackbody emission) and
// albedoOutput (R8G8B8A8_UNORM: gamma-2 encoded matte linear albedo), eliminating all CPU clipmap terrain baking and
// transfer-buffer staging uploads!
#include "planet-surface/SurfaceClipmapBakeUniforms.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "world/PhysicalBlackbodyCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer columnContextClipmap : register(t0, space0);
RWTexture2DArray<float4> heightEmissionOutput : register(u0, space1);
RWTexture2DArray<float4> albedoOutput : register(u1, space1);
ConstantBuffer<SurfaceClipmapBakeUniforms> bakeUniforms : register(b0, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b1, space2);
#else
ConstantBuffer<SurfaceClipmapBakeUniforms> bakeUniforms;
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
RWTexture2DArray<float4> heightEmissionOutput;
RWTexture2DArray<float4> albedoOutput;
#endif

static const float clipmapEmissionMinimumTemperatureKelvin = 650.0;
static const float clipmapMaximumHalfFloatValue = 60000.0;

GpuColumnContextCell loadTerrainClipmapCell(uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return columnContextClipmap.Load<GpuColumnContextCell>(cellIndex * sparseSdfColumnContextCellByteStride);
#else
    return columnContextClipmap[cellIndex];
#endif
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= 128u || threadIdentifier.y >= 128u) {
        return;
    }

    const SurfaceClipmapBakeTexel texel = resolveSurfaceClipmapBakeTexel(bakeUniforms, threadIdentifier.xy);
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(gridUniforms, texel.chartMeters);
    GpuColumnContextCell cell = blendColumnContextCells(
        loadTerrainClipmapCell(corners.index00), loadTerrainClipmapCell(corners.index10),
        loadTerrainClipmapCell(corners.index01), loadTerrainClipmapCell(corners.index11), corners.bilinearFraction);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners = resolveToroidalClipmapCornersForExactRing(
            gridUniforms, texel.chartMeters, corners.ringIndex + 1u);
        const GpuColumnContextCell coarseCell = blendColumnContextCells(
            loadTerrainClipmapCell(coarseCorners.index00), loadTerrainClipmapCell(coarseCorners.index10),
            loadTerrainClipmapCell(coarseCorners.index01), loadTerrainClipmapCell(coarseCorners.index11),
            coarseCorners.bilinearFraction);
        cell = lerpColumnContextCells(cell, coarseCell, corners.coarseRingBlendWeight);
    }

    const float surfaceElevationMeters = cell.clipmapSurfaceElevationMeters;
    const float skinTemperatureKelvin = cell.clipmapSkinTemperatureKelvin;
    const float3 matteAlbedoRgb = saturate(cell.fallbackOptics.rgb);
    const float relativeHeightMeters =
        clamp(surfaceElevationMeters - texel.baseElevationMeters, -clipmapMaximumHalfFloatValue,
              clipmapMaximumHalfFloatValue);

    float3 emissionRadianceRgb = float3(0.0, 0.0, 0.0);
    if (skinTemperatureKelvin >= clipmapEmissionMinimumTemperatureKelvin) {
        emissionRadianceRgb = min(
            computePhysicalBlackbodyLinearColor(skinTemperatureKelvin) * referenceSilicateThermalEmissivity,
            float3(clipmapMaximumHalfFloatValue, clipmapMaximumHalfFloatValue, clipmapMaximumHalfFloatValue));
    }

    // SDL binds a 1-slice 2D-array view starting at binding.layer on both Metal and D3D12, so always write slice 0.
    const uint3 writeCoordinates = uint3(texel.texelCoordinates, 0u);
    heightEmissionOutput[writeCoordinates] = float4(relativeHeightMeters, emissionRadianceRgb);
    albedoOutput[writeCoordinates] = float4(sqrt(matteAlbedoRgb), 1.0);
}
