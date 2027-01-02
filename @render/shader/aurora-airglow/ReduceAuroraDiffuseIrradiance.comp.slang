// Single-workgroup solid-angle reduction integrating the 128x128 octahedral aurora + airglow hemisphere map
// into 5 cosine-weighted directional irradiance lobes (E / pi: +Up, +East, -East, +South, -South = 80 bytes)
// consumed by deferred surface shading with zero extra fragment sampler slots.
#include "aurora-airglow/AuroraAirglowUniforms.slang"
#include "world/OctahedralNormalEncoding.slang"

#ifdef DERIVEAN_DXIL
Sampler2D<half4> auroraHemisphereRadianceTexture : register(t0, space0) : register(s0, space0);
RWStructuredBuffer<float4> auroraIrradianceLobesOutputBuffer : register(u0, space1);
ConstantBuffer<AuroraAirglowPassUniforms> uniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<AuroraAirglowPassUniforms> uniforms;
[[vk::binding(0, 0)]] Sampler2D<half4> auroraHemisphereRadianceTexture;
[[vk::binding(0, 1)]] RWStructuredBuffer<float4> auroraIrradianceLobesOutputBuffer;
#endif

groupshared float3 sharedZenithLobe[64];
groupshared float3 sharedPositiveEastLobe[64];
groupshared float3 sharedNegativeEastLobe[64];
groupshared float3 sharedPositiveSouthLobe[64];
groupshared float3 sharedNegativeSouthLobe[64];

static const float inversePiFactor = 0.31830988618;

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint localThreadIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;
    const uint hemisphereDimension = max(uniforms.dimensionsAndFrameIndex.z, 8u);
    const float inverseDimension = 1.0 / float(hemisphereDimension);
    const float texelCoordinateArea = inverseDimension * inverseDimension;

    float3 zenithSum = float3(0.0, 0.0, 0.0);
    float3 positiveEastSum = float3(0.0, 0.0, 0.0);
    float3 negativeEastSum = float3(0.0, 0.0, 0.0);
    float3 positiveSouthSum = float3(0.0, 0.0, 0.0);
    float3 negativeSouthSum = float3(0.0, 0.0, 0.0);

    for (uint texelY = groupThreadIdentifier.y; texelY < hemisphereDimension; texelY += 8u) {
        for (uint texelX = groupThreadIdentifier.x; texelX < hemisphereDimension; texelX += 8u) {
            const float2 textureCoordinate = (float2(float(texelX), float(texelY)) + float2(0.5, 0.5)) * inverseDimension;
            const float3 unnormalizedOctahedralVector = decodeUpperHemisphereOctahedralVector(textureCoordinate);
            const float lengthSquared = max(dot(unnormalizedOctahedralVector, unnormalizedOctahedralVector), 1.0e-6);
            const float inverseLength = rsqrt(lengthSquared);
            const float3 directionUnit = unnormalizedOctahedralVector * inverseLength;

            // Exact solid angle Jacobian of 45-deg-rotated upper-hemisphere octahedral projection:
            // dOmega = 2 * du * dv / ||p||^3 (integrates to exact 2*pi across [0, 1]^2).
            const float differentialSolidAngleOverPi =
                (2.0 * texelCoordinateArea * (inverseLength * inverseLength * inverseLength)) * inversePiFactor;
            const float3 sampleRadiance =
                float3(sanitizeHalfRadiance3(auroraHemisphereRadianceTexture.SampleLevel(textureCoordinate, 0.0).rgb));
            const float3 weightedFlux = sampleRadiance * differentialSolidAngleOverPi;

            zenithSum += weightedFlux * max(directionUnit.y, 0.0);
            positiveEastSum += weightedFlux * max(directionUnit.x, 0.0);
            negativeEastSum += weightedFlux * max(-directionUnit.x, 0.0);
            positiveSouthSum += weightedFlux * max(directionUnit.z, 0.0);
            negativeSouthSum += weightedFlux * max(-directionUnit.z, 0.0);
        }
    }

    sharedZenithLobe[localThreadIndex] = zenithSum;
    sharedPositiveEastLobe[localThreadIndex] = positiveEastSum;
    sharedNegativeEastLobe[localThreadIndex] = negativeEastSum;
    sharedPositiveSouthLobe[localThreadIndex] = positiveSouthSum;
    sharedNegativeSouthLobe[localThreadIndex] = negativeSouthSum;
    GroupMemoryBarrierWithGroupSync();

    for (uint stride = 32u; stride > 0u; stride >>= 1u) {
        if (localThreadIndex < stride) {
            sharedZenithLobe[localThreadIndex] += sharedZenithLobe[localThreadIndex + stride];
            sharedPositiveEastLobe[localThreadIndex] += sharedPositiveEastLobe[localThreadIndex + stride];
            sharedNegativeEastLobe[localThreadIndex] += sharedNegativeEastLobe[localThreadIndex + stride];
            sharedPositiveSouthLobe[localThreadIndex] += sharedPositiveSouthLobe[localThreadIndex + stride];
            sharedNegativeSouthLobe[localThreadIndex] += sharedNegativeSouthLobe[localThreadIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (localThreadIndex == 0u) {
        auroraIrradianceLobesOutputBuffer[0u] = float4(sharedZenithLobe[0u], 0.0);
        auroraIrradianceLobesOutputBuffer[1u] = float4(sharedPositiveEastLobe[0u], 0.0);
        auroraIrradianceLobesOutputBuffer[2u] = float4(sharedNegativeEastLobe[0u], 0.0);
        auroraIrradianceLobesOutputBuffer[3u] = float4(sharedPositiveSouthLobe[0u], 0.0);
        auroraIrradianceLobesOutputBuffer[4u] = float4(sharedNegativeSouthLobe[0u], 0.0);
    }
}
