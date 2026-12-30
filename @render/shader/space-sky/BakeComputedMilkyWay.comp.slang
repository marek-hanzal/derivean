#include "space-sky/ComputedMilkyWay.slang"
#include "space-sky/DeepSkyNebulaeAndClusters.slang"

// One-time startup GPU compute bake of the physically computed 3D Milky Way radiative-transfer model
// into a 2048x1024 RGBA8_UNORM equirectangular texture (rgb = sqrt(radiance * 0.5), a = dust transmittance; 8.00 MiB).
#ifdef DERIVEAN_DXIL
WTexture2D<float4> computedMilkyWayOutput : register(u0, space1);
#else
WTexture2D<float4> computedMilkyWayOutput;
#endif

static const uint computedMilkyWayWidthTexels = 2048u;
static const uint computedMilkyWayHeightTexels = 1024u;
static const float computedMilkyWayPi = 3.14159265359;

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= computedMilkyWayWidthTexels || threadIdentifier.y >= computedMilkyWayHeightTexels) {
        return;
    }

    const float horizontalCoordinate = (float(threadIdentifier.x) + 0.5) / float(computedMilkyWayWidthTexels);
    const float verticalCoordinate = (float(threadIdentifier.y) + 0.5) / float(computedMilkyWayHeightTexels);
    const float galacticLongitudeRadians = (horizontalCoordinate - 0.5) * (2.0 * computedMilkyWayPi);
    const float galacticLatitudeRadians = (0.5 - verticalCoordinate) * computedMilkyWayPi;
    const float cosineLatitude = cos(galacticLatitudeRadians);
    const float3 galacticDirection = float3(
        cosineLatitude * cos(galacticLongitudeRadians),
        cosineLatitude * sin(galacticLongitudeRadians),
        sin(galacticLatitudeRadians));

    const MilkyWaySample sample = evaluateComputedMilkyWay(galacticDirection);
    const float3 deepSkyRadiance = evaluateBakedDiffuseDeepSkyObjects(galacticDirection);
    const float3 encodedRadiance = sqrt(saturate((sample.radiance + deepSkyRadiance) * 0.5));
    computedMilkyWayOutput.Store(threadIdentifier.xy, float4(encodedRadiance, saturate(sample.dustTransmittance)));
}
