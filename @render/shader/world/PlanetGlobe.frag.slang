#include "world/CameraDisplayTransform.slang"
#include "world/PhysicalBlackbodyCommon.slang"
#include "world/WorldSurfaceVertex.slang"
#include "world/SkyDomeUniforms.slang"

struct WorldFragmentUniforms {
    float4 shadingDirection;
    float4 cameraExposureAndLightingScale;
    float4 orbitalDisplayFlags;
    float4 orbitalFlatParams;
    float4 orbitalDiagnosticParameters;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<WorldFragmentUniforms> worldFragmentUniforms : register(b0, space3);
ConstantBuffer<SkyDomeUniforms> worldSkyUniforms : register(b1, space3);
#else
ConstantBuffer<WorldFragmentUniforms> worldFragmentUniforms;
ConstantBuffer<SkyDomeUniforms> worldSkyUniforms;
#endif

static const float kPi = 3.14159265358979323846;
static const float kInvPi = 0.31830988618379067154;

#include "world/lighting/OrbitalSurfaceLight.slang"
#include "world/display/OrbitalScientificRelief.slang"
#include "world/lighting/OrbitalAtmosphericTransport.slang"

[shader("fragment")]
float4 fsMain(VertexOutput input) : SV_Target {
    const bool isOrbitalUnlit = worldFragmentUniforms.orbitalDisplayFlags.x > 0.5;
    const bool isOrbitalFlatMap = worldFragmentUniforms.orbitalFlatParams.x > 0.5;
    const uint orbitalDiagnosticOverlayMode = uint(worldFragmentUniforms.orbitalDiagnosticParameters.x + 0.5);

    if (isOrbitalFlatMap) {
        if (abs(input.cellCoordinate.x) > kPi || abs(input.cellCoordinate.y) > kPi * 0.5) {
            discard;
        }
    }
    const float3 geometricNormal = normalize(input.normalDirection);
    const float flatMapLongitudeRadians = input.cellCoordinate.x + worldFragmentUniforms.orbitalFlatParams.y;
    const float flatMapLatitudeRadians = input.cellCoordinate.y;
    float3 orbitalRadialDirection = float3(0.0);
    if (isOrbitalFlatMap) {
        // Interpolation in the chart is linear in angles. A duplicated polar corner cannot
        // provide the longitude of interior fragments through a Cartesian direction varying.
        float latitudeSine;
        float latitudeCosine;
        float longitudeSine;
        float longitudeCosine;
        sincos(flatMapLatitudeRadians, latitudeSine, latitudeCosine);
        sincos(flatMapLongitudeRadians, longitudeSine, longitudeCosine);
        orbitalRadialDirection = float3(
            latitudeCosine * longitudeCosine, latitudeSine, -latitudeCosine * longitudeSine
        );
    } else {
        orbitalRadialDirection = normalize(input.globePosition);
    }

    float3 linearColor = float3(0.0, 0.0, 0.0);
    if (orbitalDiagnosticOverlayMode > 0u) {
        linearColor = applyOrbitalScientificRelief(input, orbitalDiagnosticOverlayMode, orbitalRadialDirection, geometricNormal);
    } else {
        const float3 illumination = evaluateOrbitalGlobeLight(
            orbitalRadialDirection, geometricNormal, normalize(worldFragmentUniforms.shadingDirection.xyz),
            1.0, isOrbitalUnlit, worldFragmentUniforms.cameraExposureAndLightingScale.y,
            worldFragmentUniforms.cameraExposureAndLightingScale.z
        );
        const float3 reflectedRadiance = input.opticsOrDiagnostic.xyz * illumination * kInvPi;
        const float3 emittedRadiance =
            computePhysicalBlackbodyLinearColor(input.temperatureKelvin) * input.opticsOrDiagnostic.w;
        float3 radiance = reflectedRadiance + emittedRadiance;
        if (!isOrbitalFlatMap && !isOrbitalUnlit) {
            radiance = applyOrbitalAtmosphericTransport(
                radiance, input.globePosition, worldFragmentUniforms.orbitalDisplayFlags.y, worldSkyUniforms
            );
        }
        linearColor = applyAgxToneMapping(radiance, worldFragmentUniforms.cameraExposureAndLightingScale.x);
    }

    if (isOrbitalFlatMap) {
        // Subtle 30-degree cartographic graticule on the 2:1 flat map.
        const float longitudeDegrees = degrees(flatMapLongitudeRadians);
        const float latitudeDegrees = degrees(flatMapLatitudeRadians);
        const float longitudeFilter = max(fwidth(longitudeDegrees), 0.12);
        const float latitudeFilter = max(fwidth(latitudeDegrees), 0.12);
        const float longitudeDistance = abs(frac(longitudeDegrees / 30.0 + 0.5) - 0.5) * 30.0;
        const float latitudeDistance = abs(frac(latitudeDegrees / 30.0 + 0.5) - 0.5) * 30.0;
        const float gridLine = max(
            1.0 - smoothstep(0.0, longitudeFilter * 1.1, longitudeDistance),
            1.0 - smoothstep(0.0, latitudeFilter * 1.1, latitudeDistance)
        );
        linearColor = lerp(linearColor, float3(0.45, 0.58, 0.72), gridLine * 0.14);
    }

    return float4(encodeLinearToSrgb(linearColor), 1.0);
}
