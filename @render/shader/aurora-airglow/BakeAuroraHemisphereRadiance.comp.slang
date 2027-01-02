// Bakes a 128x128 octahedral upper-hemisphere aurora + airglow radiance map in local tangent chart coordinates
// (East, Up, South) for 1-tap ocean/fjord/lake reflections and downstream 5-lobe diffuse terrain GI reduction.
#include "aurora-airglow/AuroraAirglowPhysics.slang"
#include "aurora-airglow/AuroraAirglowUniforms.slang"
#include "world/OctahedralNormalEncoding.slang"

#ifdef DERIVEAN_DXIL
WTexture2D<half4> auroraHemisphereRadianceOutputTexture : register(u0, space1);
ConstantBuffer<AuroraAirglowPassUniforms> uniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<AuroraAirglowPassUniforms> uniforms;
[[vk::binding(0, 1)]] WTexture2D<half4> auroraHemisphereRadianceOutputTexture;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint hemisphereDimension = uniforms.dimensionsAndFrameIndex.z;
    if (threadIdentifier.x >= hemisphereDimension || threadIdentifier.y >= hemisphereDimension) {
        return;
    }

    const float inverseDimension = 1.0 / max(float(hemisphereDimension), 1.0);
    const float2 textureCoordinate = (float2(threadIdentifier.xy) + float2(0.5, 0.5)) * inverseDimension;
    const float3 localChartDirectionUnit = normalize(decodeUpperHemisphereOctahedralVector(textureCoordinate));
    const float3 worldDirectionUnit = normalize(
        uniforms.chartEastWorldAndReserved.xyz * localChartDirectionUnit.x +
        uniforms.chartUpWorldAndReserved.xyz * localChartDirectionUnit.y +
        uniforms.chartSouthWorldAndReserved.xyz * localChartDirectionUnit.z);

    // Attenuate reflected/ambient upper-atmosphere emission by lower-atmosphere transmittance and cloud deck coverage
    // so optically thick planets (e.g., 92-bar overcast atmospheres) never transmit aurora through opaque clouds.
    const float verticalTransmittance = saturate(uniforms.previousWorldRightAndVerticalTransmittance.w);
    const float cloudAttenuation = 1.0 - 0.72 * saturate(uniforms.previousWorldLookAndCloudCoverage.w);
    const float elevationTransmission = lerp(verticalTransmittance * verticalTransmittance, verticalTransmittance,
                                             saturate(localChartDirectionUnit.y * 2.0));
    const float surfaceTransmissionFactor = elevationTransmission * cloudAttenuation;

    float3 skyRadiance = float3(0.0, 0.0, 0.0);
    if (surfaceTransmissionFactor > 1.0e-4) {
        skyRadiance = evaluateSurfaceAuroraAndAirglowAlongRay(
                          uniforms.observerPositionAndPlanetRadiusMeters.xyz, worldDirectionUnit,
                          uniforms.observerPositionAndPlanetRadiusMeters.w,
                          uniforms.sunDirectionAndOccluderRadiusMeters.w, uniforms.worldRightAndScaleHeightMeters.w,
                          uniforms.sunDirectionAndOccluderRadiusMeters.xyz, uniforms.worldLookAndElapsedSeconds.w,
                          uniforms.worldUpAndEmissionScale.w, 0.5, 12) *
                      surfaceTransmissionFactor;
    }

    auroraHemisphereRadianceOutputTexture.Store(threadIdentifier.xy,
                                                half4(clampLinearRadianceToSafeHalf3(skyRadiance), half(1.0h)));
}
