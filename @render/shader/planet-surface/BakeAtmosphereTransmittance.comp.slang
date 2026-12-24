#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "world/SurfaceAtmosphericLighting.slang"

// Cached 256x64 2D direct Beer-Lambert atmospheric transmittance lookup baker parameterized by
// (sqrt(horizon-clamped zenith cosine fraction), sqrt(altitude fraction)). Dispatched strictly when planetary
// radius, scale height, pressure, or atmospheric optics change (0.00 ms/frame steady-state).
// References: Bruneton & Neyret (2008); Hillaire (2020); ISO/CIE 11664-2:2022 (docs/credits.md).
#ifdef DERIVEAN_DXIL
RWTexture2D<float4> directTransmittanceOutput : register(u0, space1);
ConstantBuffer<AtmosphereTransmittanceBakeUniforms> bakeUniforms : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniform buffers before writable storage textures.
ConstantBuffer<AtmosphereTransmittanceBakeUniforms> bakeUniforms;
RWTexture2D<float4> directTransmittanceOutput;
#endif

static const uint directTransmittanceWidthCount = 256u;
static const uint directTransmittanceHeightCount = 64u;

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= directTransmittanceWidthCount || threadIdentifier.y >= directTransmittanceHeightCount) {
        return;
    }

    const bool bakeActive = bakeUniforms.planetRadiusScaleHeightAndPressure.w > 0.5 &&
        bakeUniforms.planetRadiusScaleHeightAndPressure.z > 0.0;
    if (!bakeActive) {
        directTransmittanceOutput[threadIdentifier.xy] = float4(1.0, 1.0, 1.0, 1.0);
        return;
    }

    const float planetRadiusMeters = max(bakeUniforms.planetRadiusScaleHeightAndPressure.x, 1.0);
    const float safeScaleHeightMeters = max(bakeUniforms.planetRadiusScaleHeightAndPressure.y, 1.0);
    const float pressureScale = bakeUniforms.planetRadiusScaleHeightAndPressure.z;
    const float topHeightMeters = atmosphereTopInScaleHeights * safeScaleHeightMeters;

    const float altitudeSquareRoot = float(threadIdentifier.y) / directTransmittanceMaximumYIndex;
    const float altitudeMeters = altitudeSquareRoot * altitudeSquareRoot * topHeightMeters;
    const float sampleRadiusMeters = planetRadiusMeters + altitudeMeters;
    const float radiusRatio = planetRadiusMeters / max(sampleRadiusMeters, 1.0);
    const float horizonCosine = -sqrt(max(0.0, 1.0 - radiusRatio * radiusRatio));

    const float zenithSquareRoot = float(threadIdentifier.x) / directTransmittanceMaximumXIndex;
    const float lightZenithCosine = lerp(horizonCosine, 1.0, zenithSquareRoot * zenithSquareRoot);
    const float lightHorizontalSine = sqrt(max(0.0, 1.0 - lightZenithCosine * lightZenithCosine));

    const float3 samplePositionMeters = float3(0.0, sampleRadiusMeters, 0.0);
    const float3 lightDirectionUnit = float3(lightHorizontalSine, lightZenithCosine, 0.0);
    const float3 directTransmittanceRgb = evaluateSurfaceAtmosphericDirectTransmittance(
        samplePositionMeters, lightDirectionUnit, planetRadiusMeters, safeScaleHeightMeters,
        pressureScale, 0.0, bakeUniforms.atmosphericOptics
    );
    directTransmittanceOutput[threadIdentifier.xy] = float4(saturate(directTransmittanceRgb), 1.0);
}
