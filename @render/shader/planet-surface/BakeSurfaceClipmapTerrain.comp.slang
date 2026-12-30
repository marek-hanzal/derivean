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

struct TerrainClipmapBakeSample {
    float3 fallbackAlbedoRgb;
    float surfaceElevationMeters;
    float skinTemperatureKelvin;
};

TerrainClipmapBakeSample loadTerrainClipmapBakeSample(uint cellIndex) {
    TerrainClipmapBakeSample sample;
#ifdef DERIVEAN_DXIL
    const uint baseByteOffset = cellIndex * sparseSdfColumnContextCellByteStride;
    sample.fallbackAlbedoRgb = asfloat(columnContextClipmap.Load3(baseByteOffset + 96u));
    const float2 elevationAndTemperature = asfloat(columnContextClipmap.Load2(baseByteOffset + 168u));
    sample.surfaceElevationMeters = elevationAndTemperature.x;
    sample.skinTemperatureKelvin = elevationAndTemperature.y;
#else
    sample.fallbackAlbedoRgb = columnContextClipmap[cellIndex].fallbackOptics.rgb;
    sample.surfaceElevationMeters = columnContextClipmap[cellIndex].clipmapSurfaceElevationMeters;
    sample.skinTemperatureKelvin = columnContextClipmap[cellIndex].clipmapSkinTemperatureKelvin;
#endif
    return sample;
}

TerrainClipmapBakeSample blendTerrainClipmapBakeCorners(SparseSdfToroidalCornerQuery corners) {
    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;
    const TerrainClipmapBakeSample sample00 = loadTerrainClipmapBakeSample(corners.index00);
    const TerrainClipmapBakeSample sample10 = loadTerrainClipmapBakeSample(corners.index10);
    const TerrainClipmapBakeSample sample01 = loadTerrainClipmapBakeSample(corners.index01);
    const TerrainClipmapBakeSample sample11 = loadTerrainClipmapBakeSample(corners.index11);
    TerrainClipmapBakeSample result;
    result.fallbackAlbedoRgb = sample00.fallbackAlbedoRgb * weight00 + sample10.fallbackAlbedoRgb * weight10 +
                               sample01.fallbackAlbedoRgb * weight01 + sample11.fallbackAlbedoRgb * weight11;
    result.surfaceElevationMeters = sample00.surfaceElevationMeters * weight00 +
                                    sample10.surfaceElevationMeters * weight10 +
                                    sample01.surfaceElevationMeters * weight01 +
                                    sample11.surfaceElevationMeters * weight11;
    result.skinTemperatureKelvin = sample00.skinTemperatureKelvin * weight00 +
                                   sample10.skinTemperatureKelvin * weight10 +
                                   sample01.skinTemperatureKelvin * weight01 +
                                   sample11.skinTemperatureKelvin * weight11;
    return result;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= 128u || threadIdentifier.y >= 128u) {
        return;
    }

    const SurfaceClipmapBakeTexel texel = resolveSurfaceClipmapBakeTexel(bakeUniforms, threadIdentifier.xy);
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(gridUniforms, texel.chartMeters);
    TerrainClipmapBakeSample sample = blendTerrainClipmapBakeCorners(corners);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners = resolveToroidalClipmapCornersForExactRing(
            gridUniforms, texel.chartMeters, corners.ringIndex + 1u);
        const TerrainClipmapBakeSample coarseSample = blendTerrainClipmapBakeCorners(coarseCorners);
        sample.fallbackAlbedoRgb =
            lerp(sample.fallbackAlbedoRgb, coarseSample.fallbackAlbedoRgb, corners.coarseRingBlendWeight);
        sample.surfaceElevationMeters =
            lerp(sample.surfaceElevationMeters, coarseSample.surfaceElevationMeters, corners.coarseRingBlendWeight);
        sample.skinTemperatureKelvin =
            lerp(sample.skinTemperatureKelvin, coarseSample.skinTemperatureKelvin, corners.coarseRingBlendWeight);
    }

    const float surfaceElevationMeters = sample.surfaceElevationMeters;
    const float skinTemperatureKelvin = sample.skinTemperatureKelvin;
    const float3 matteAlbedoRgb = saturate(sample.fallbackAlbedoRgb);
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
