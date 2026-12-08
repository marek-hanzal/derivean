#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/material/PhaseEquilibrium.slang"
#include "simulation/PlanetSurfaceMaterialCommon.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/CameraSubmergenceState.slang"
#include "world/OrbitalPlayerArrow.slang"
#include "world/PhysicalBlackbodyCommon.slang"
#include "world/SubmergedOpticsCommon.slang"
#include "world/SurfaceGrain.slang"
#include "world/WorldSurfaceVertex.slang"

struct WorldFragmentUniforms {
    float4 viewFlags;            // x = isOrbitalGlobe [0/1], y = isSurfaceHorizon [0/1], z = domain3ClipHalfSpanMeters, w = atmosphericLightingWeight [0..1]
    float4 shadingDirection;     // xyz = normalized sun direction (ENU on surface, ECEF in orbit), w = sunElevationSine
    float4 horizonClipCenterAndPlanetRadius; // xy = translated D3 footprint center, z = planet radius [m]
    SurfaceGrainUniforms surfaceGrain;
    float4 cameraPositionAndExposure; // xyz = active camera position (m), w = frame AgX exposure
    float4 sunDirectRadiance;    // rgb = Beer-Lambert direct solar irradiance, w = surfaceAtmosphericOpticalDepthScale (P / 101,325 Pa)
    float4 skyAmbientRadiance;   // rgb = zenith hemisphere sky fill, w = cameraSubmergenceDepthMeters (#127)
    float4 skySideRadiance;      // rgb = sunward horizon sky fill, w = submergedFluidMaterialIndex (#127)
    float4 skyAntiRadiance;      // rgb = anti-solar horizon sky fill, w = submergedFluidTemperatureKelvin (#127)
    float4 groundBounceRadiance; // rgb = sunlit ground bounce, w = authoritative solarIrradianceScale (#126)
    float4 orbitalDisplayFlags;  // x = orbitalUnlitEnabled [0/1], y = display pixel scale, z = orbital display radius
    float4 orbitalFlatParams;    // x = isFlatMap [0/1], y = centerEastLonRad, z = centerLatRad, w = flatZoom
    float4 orbitalPlayerFlatPose; // xy = longitude and latitude, zw = heading in chart coordinates
    float4 orbitalDiagnosticParameters; // x = orbitalDiagnosticOverlayMode [0..9], y = inverseLogCrustAgeScale
};

struct ShadowFragmentUniforms {
    float4x4 lightViewProjectionMatrices[4];
    float4 cascadeSplitsMeters;
    float4 cascadeDepthBiases;
    float4 shadowParams; // x = texelSize, y = unused, z = active [0/1], w = reserved
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<WorldFragmentUniforms> worldFragmentUniforms : register(b0, space3);
ConstantBuffer<ShadowFragmentUniforms> shadowFragmentUniforms : register(b1, space3);
ConstantBuffer<SkyDomeUniforms> worldSkyUniforms : register(b2, space3);
Sampler2D shadowMap0 : register(t0, space2) : register(s0, space2);
Sampler2D shadowMap1 : register(t1, space2) : register(s1, space2);
Sampler2D shadowMap2 : register(t2, space2) : register(s2, space2);
Sampler2D shadowMap3 : register(t3, space2) : register(s3, space2);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t4, space2);
StructuredBuffer<CameraSubmergenceState> cameraSubmergenceState : register(t5, space2);
#else
ConstantBuffer<WorldFragmentUniforms> worldFragmentUniforms;
ConstantBuffer<ShadowFragmentUniforms> shadowFragmentUniforms;
ConstantBuffer<SkyDomeUniforms> worldSkyUniforms;
Sampler2D shadowMap0;
Sampler2D shadowMap1;
Sampler2D shadowMap2;
Sampler2D shadowMap3;
StructuredBuffer<GpuMaterialParameters> materialTable;
StructuredBuffer<CameraSubmergenceState> cameraSubmergenceState;
#endif

static const float kPi = 3.14159265358979323846;
static const float kInvPi = 0.31830988618379067154;
static const float kVogelFulcherMeltRheologyModel = 1.0;
static const float granularCoulombRheologyModel = 2.0;
static const float rigidSolidRheologyModel = 3.0;

#include "world/lighting/SurfaceShadowSampling.slang"

#include "world/lighting/AtmosphericSurfaceLight.slang"

#include "world/lighting/OrbitalSurfaceLight.slang"

#include "world/material/HorizonSurfaceMaterial.slang"

#include "world/material/SurfaceThermalEmission.slang"

#include "world/material/SurfaceMaterialDetail.slang"

#include "world/lighting/ContinuumSurfaceReflection.slang"

#include "world/display/OrbitalScientificRelief.slang"
#include "world/lighting/OrbitalAtmosphericTransport.slang"

[shader("fragment")]
float4 fsMain(VertexOutput input, bool isFrontFace : SV_IsFrontFace) : SV_Target {
    const bool isOrbitalGlobeView = (worldFragmentUniforms.viewFlags.x > 0.5);
    const bool isSurfaceHorizonPass = (worldFragmentUniforms.viewFlags.y > 0.5);
    const bool isOrbitalUnlit = isOrbitalGlobeView && (worldFragmentUniforms.orbitalDisplayFlags.x > 0.5);
    const bool isOrbitalFlatMap = isOrbitalGlobeView && (worldFragmentUniforms.orbitalFlatParams.x > 0.5);
    const uint orbitalDiagnosticOverlayMode =
        isOrbitalGlobeView ? uint(worldFragmentUniforms.orbitalDiagnosticParameters.x + 0.5) : 0u;
    const float atmosphericWeight = saturate(worldFragmentUniforms.viewFlags.w);
    const bool isSurfaceUnderside = (!isOrbitalGlobeView && !isFrontFace);
    const CameraSubmergenceState authoritativeSubmergence = cameraSubmergenceState[0];
    const float cameraSubmergenceDepthMeters =
        isOrbitalGlobeView ? 0.0 : authoritativeSubmergence.depthMeters;
    float3 submergedPositionRightPerPixel = float3(0.0);
    float3 submergedPositionDownPerPixel = float3(0.0);
    if (cameraSubmergenceDepthMeters > 0.0) {
        submergedPositionRightPerPixel = ddx(input.surfaceLocalPosition);
        submergedPositionDownPerPixel = ddy(input.surfaceLocalPosition);
    }
    if (isOrbitalFlatMap) {
        if (abs(input.cellCoordinate.x) > kPi || abs(input.cellCoordinate.y) > kPi * 0.5) {
            discard;
        }
    }
    if (isSurfaceHorizonPass) {
        const float2 relativeToDomain3Center =
            input.cellCoordinate - worldFragmentUniforms.horizonClipCenterAndPlanetRadius.xy;
        const float clipHalfSpan = worldFragmentUniforms.viewFlags.z;
        if (abs(relativeToDomain3Center.x) < clipHalfSpan &&
            abs(relativeToDomain3Center.y) < clipHalfSpan) {
            discard;
        }
    }

    const float3 rawGeometricNormal = normalize(input.normalDirection);
    const float3 geometricNormal = isSurfaceUnderside ? -rawGeometricNormal : rawGeometricNormal;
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
    } else if (isOrbitalGlobeView) {
        orbitalRadialDirection = normalize(input.surfaceLocalPosition);
    }

    float3 linearColor = float3(0.0, 0.0, 0.0);
    if (orbitalDiagnosticOverlayMode > 0u) {
        linearColor = applyOrbitalScientificRelief(input, orbitalDiagnosticOverlayMode, orbitalRadialDirection, geometricNormal);
    } else {
        float surfaceTemperatureKelvin;
        const uint materialIndex = resolveSurfaceFragmentMaterial(input, isSurfaceHorizonPass, surfaceTemperatureKelvin);

        const GpuMaterialParameters material = materialTable[materialIndex];

        const uint surfaceFaceSlot = input.packedHorizonMaterialIndicesOrSurfaceFaceSlot;
        const bool isLocalTopFace = !isSurfaceHorizonPass && (surfaceFaceSlot == 0u || surfaceFaceSlot == 5u);
        if (isLocalTopFace && isSurfaceUnderside && cameraSubmergenceDepthMeters > 0.0 &&
            materialIndex == kWaterMaterialIndex && uint(authoritativeSubmergence.materialIndex + 0.5) == kWaterMaterialIndex) {
            const float3 waterRayOffset = input.surfaceLocalPosition - worldFragmentUniforms.cameraPositionAndExposure.xyz;
            const float waterPathMeters = length(waterRayOffset);
            const float3 waterRay = waterRayOffset / waterPathMeters;
            const float3 waterRayRightPerPixel =
                (submergedPositionRightPerPixel - waterRay * dot(waterRay, submergedPositionRightPerPixel)) / waterPathMeters;
            const float3 waterRayDownPerPixel =
                (submergedPositionDownPerPixel - waterRay * dot(waterRay, submergedPositionDownPerPixel)) / waterPathMeters;
            const float3 faceNormal = normalize(cross(submergedPositionRightPerPixel, submergedPositionDownPerPixel));
            const float3 outwardNormal = faceNormal.y >= 0.0 ? faceNormal : -faceNormal;
            const SubmergedOptics optics = evaluateSubmergedOptics(
                cameraSubmergenceDepthMeters, authoritativeSubmergence.temperatureKelvin, material,
                worldSkyUniforms.skyAmbientIrradiance.xyz, worldSkyUniforms.sunDirectIrradiance.xyz,
                worldSkyUniforms.submergedSunDirection.y
            );
            const float3 radiance = evaluateSubmergedWaterInterface(
                optics, waterRay, waterRayRightPerPixel, waterRayDownPerPixel, outwardNormal, waterPathMeters,
                material.phaseThermalAndOptical.y, worldSkyUniforms
            );
            const float exposure = worldFragmentUniforms.cameraPositionAndExposure.w;
            return float4(encodeLinearToSrgb(applyAgxToneMapping(radiance, exposure)), 1.0);
        }

        const float3 sunDirection = normalize(worldFragmentUniforms.shadingDirection.xyz);

        const float borderDistance = min(
            min(input.cellCoordinate.x, 1.0 - input.cellCoordinate.x),
            min(input.cellCoordinate.y, 1.0 - input.cellCoordinate.y)
        );
        const float voxelEdgeFactor = lerp(0.975, 1.0, smoothstep(0.0, 0.04, borderDistance));
        const float edgeFactor = (isSurfaceHorizonPass || isOrbitalGlobeView)
            ? 1.0
            : lerp(voxelEdgeFactor, 1.0, clamp(input.smoothSurfaceFactor, 0.0, 1.0));

        const SurfaceMaterialDetail detail = evaluateSurfaceMaterialDetail(
            input, material, surfaceTemperatureKelvin, isOrbitalGlobeView, isSurfaceHorizonPass,
            geometricNormal, atmosphericWeight
        );

        const float openOcclusion = saturate(input.ambientOcclusionFactor);
        const float3 cameraOffset = worldFragmentUniforms.cameraPositionAndExposure.xyz - input.surfaceLocalPosition;
        const float viewRangeMeters = length(cameraOffset);
        const float3 viewDir = cameraOffset / max(viewRangeMeters, 1.0e-4);

        const float3 reflectedRadiance = evaluateContinuumSurfaceReflection(
            detail, input.surfaceLocalPosition, geometricNormal, sunDirection, orbitalRadialDirection, viewDir, viewRangeMeters,
            openOcclusion, atmosphericWeight, isOrbitalGlobeView, isOrbitalUnlit, material.phaseThermalAndOptical.y
        );

        const float3 thermalEmissionRadiance = evaluateSurfaceThermalEmission(
            detail.rawBlackbody, detail.magmaSkinBlendWeight, detail.organicMacroNoise, detail.surfaceGrainTone,
            isSurfaceHorizonPass, geometricNormal, input.surfaceLocalPosition
        );

        float3 hdrRadiance = (reflectedRadiance + thermalEmissionRadiance) * edgeFactor;

        // Incandescent fluid remains opaque at the underside (#127).
        if (isSurfaceUnderside && detail.rawBlackbody.x > 1.0e-5) {
            hdrRadiance = max(hdrRadiance * 0.65, thermalEmissionRadiance * 0.85);
        }
        if (cameraSubmergenceDepthMeters > 0.0) {
            const uint submergedMaterialIndex = min(uint(authoritativeSubmergence.materialIndex + 0.5), 127u);
            const float3 skyIrradiance = worldFragmentUniforms.skyAmbientRadiance.xyz;
            const float3 directSolarIrradiance = worldFragmentUniforms.sunDirectRadiance.xyz;
            const SubmergedOptics optics = evaluateSubmergedOptics(
                cameraSubmergenceDepthMeters, authoritativeSubmergence.temperatureKelvin, materialTable[submergedMaterialIndex],
                skyIrradiance, directSolarIrradiance, worldFragmentUniforms.shadingDirection.w
            );
            hdrRadiance = transmitThroughSubmergedMedium(optics, hdrRadiance, viewRangeMeters);
        }

        if (isOrbitalGlobeView && !isOrbitalFlatMap && !isOrbitalUnlit) {
            hdrRadiance = applyOrbitalAtmosphericTransport(
                hdrRadiance, input.surfaceLocalPosition, worldFragmentUniforms.orbitalDisplayFlags.z, worldSkyUniforms
            );
        }
        linearColor = applyAgxToneMapping(hdrRadiance, worldFragmentUniforms.cameraPositionAndExposure.w);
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
        const float displayPixelScale = worldFragmentUniforms.orbitalDisplayFlags.y;
        const float arrowDistance = flatMapPlayerArrowDistance(
            float2(flatMapLongitudeRadians, flatMapLatitudeRadians), worldFragmentUniforms.orbitalPlayerFlatPose,
            displayPixelScale
        );
        linearColor = shadeOrbitalPlayerArrow(linearColor, arrowDistance, displayPixelScale);
    }

    return float4(encodeLinearToSrgb(linearColor), 1.0);
}
