#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceAttributeUnpacking.slang"
#include "planet-surface/VolumetricTerrainCommon.slang"
#include "three-band-terrain/BreaklineMeshletCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ByteAddressBuffer horizonRingVertices : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<float4> horizonRingVertices;
#endif

float4 loadHorizonRingVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return horizonRingVertices.Load<float4>(wordIndex * 16u);
#else
    return horizonRingVertices[wordIndex];
#endif
}

// Indexed vertex-pull shader for Band C (65.5..262.1 km) ridge-preserving curved spherical horizon rings.
// Uses the exact same cancellation-free gnomonic projection as Band A and Band B for watertight 65.5 km continuity.
[shader("vertex")]
HorizonRingVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint wordBase = 2u * vertexIdentifier;
    const float4 positionAndShadowVisibility = loadHorizonRingVertexWord(wordBase);
    const float4 octahedralNormalAndThermalAlbedo = loadHorizonRingVertexWord(wordBase + 1u);

    const float2 chartMeters = positionAndShadowVisibility.xz;
    const float elevationMeters = positionAndShadowVisibility.y;
    const float distantShadowVisibility = saturate(positionAndShadowVisibility.w);
    const float3 curvedNormalUnit = decodeOctahedralChartUnitNormal(octahedralNormalAndThermalAlbedo.xy);
    const float packedTemperatureWord = octahedralNormalAndThermalAlbedo.z;
    const float packedAlbedoWord = octahedralNormalAndThermalAlbedo.w;
    const float surfaceTemperatureKelvin = unpackSurfaceTemperatureKelvin(packedTemperatureWord);
    const float authoritativeMoltenPlateFlag = unpackSurfaceMagmaMoltenPlateFlag(packedTemperatureWord);
    const float3 linearAlbedo = unpackSurfaceMatteAlbedo(packedAlbedoWord);
    const float4 opticalChannels = unpackSurfaceOpticalChannels(packedTemperatureWord, packedAlbedoWord);

    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const GnomonicCurvedSurfaceProjection projection =
        evaluateGnomonicCurvedSurfaceProjection(chartMeters, elevationMeters, uniforms.eyeMetersAndRadius);

    HorizonRingVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(projection.eyeRelativePointMeters, 1.0));
    output.worldCurvedNormal = curvedNormalUnit;
    output.materialCoordinatesMeters = float3(chartMeters.x, elevationMeters, chartMeters.y);
    output.surfaceOffsetFromEyeMeters = projection.eyeRelativePointMeters;
    output.planetCenteredPosition = projection.projectedPointMeters / planetRadiusMeters + float3(0.0, 1.0, 0.0);
    output.linearAlbedoAndDistantShadowVisibility = float4(linearAlbedo, distantShadowVisibility);
    output.opticalChannelsAndTemperature =
        float4(opticalChannels.x, opticalChannels.y, opticalChannels.w, surfaceTemperatureKelvin);
    output.moltenPlateFlag = authoritativeMoltenPlateFlag;
    return output;
}
