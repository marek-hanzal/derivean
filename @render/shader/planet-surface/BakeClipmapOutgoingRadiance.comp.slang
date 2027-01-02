#include "planet-surface/SurfaceClipmapBakeUniforms.slang"
#include "planet-surface/SurfaceClipmapSampling.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "world/CloudShadows.slang"
#include "world/SkyAtmosphericShell.slang"

// Pass 1 of the unified GPU clipmap global-illumination baker: evaluates authoritative finite-difference
// terrain normal and coarse horizon sun visibility at each toroidal clipmap texel, then writes unified
// outgoing diffuse surface radiance:
//   L_out = blackbodyEmission(T_skin) + matteAlbedo * (sunIrradiance * max(0, n.s) * coarseSunVis
//                                                    + moonLightTint * moonIrradiance * max(0, n.m))
// into heightRadianceOutput (r = relativeHeightMeters, gba = unifiedOutgoingRadianceRgb).
#ifdef DERIVEAN_DXIL
Sampler2DArray heightEmissionClipmap : register(t0, space0) : register(s0, space0);
Sampler2DArray albedoClipmap : register(t1, space0) : register(s1, space0);
RWTexture2DArray<float4> heightRadianceOutput : register(u0, space1);
ConstantBuffer<SurfaceClipmapBakeUniforms> bakeUniforms : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
// SDL binds a 1-slice 2D-array view starting at binding.layer on both Metal and D3D12, so write slice 0.
ConstantBuffer<SurfaceClipmapBakeUniforms> bakeUniforms;
Sampler2DArray heightEmissionClipmap;
Sampler2DArray albedoClipmap;
RWTexture2DArray<float4> heightRadianceOutput;
#endif

static const float maximumOutgoingHalfFloatRadiance = 60000.0;

float evaluateCoarseHorizonVisibility(SurfaceClipmapUniforms clipmap, float2 chartMeters, float surfaceElevationMeters,
                                      float3 radialUp, float3 lightDirection, float planetRadiusMeters,
                                      int baseRingIndex, float horizonZenithCosine, float solarAngularRadiusRadians) {
    const float lightSineElevation = clamp(dot(radialUp, lightDirection), -1.0, 1.0);
    if (lightSineElevation <= horizonZenithCosine - solarAngularRadiusRadians) {
        return 0.0;
    }
    const float3 tangentRaw = lightDirection - radialUp * lightSineElevation;
    const float tangentLength = length(tangentRaw);
    if (tangentLength < 1.0e-5) {
        return 1.0;
    }
    const float3 lightAzimuth = tangentRaw / tangentLength;
    const float inversePlanetRadius = 1.0 / max(planetRadiusMeters, 1.0);
    const float safeRadialUpY = max(radialUp.y, 0.05);
    const float2 lightChartStep =
        (lightAzimuth.xz - (chartMeters * inversePlanetRadius) * lightAzimuth.y) / safeRadialUpY;
    const float lightElevationRadians = asin(lightSineElevation);

    float stepDistanceMeters =
        baseRingIndex == 0 ? 12.0 : (baseRingIndex == 1 ? 128.0 : (baseRingIndex == 2 ? 2048.0 : 32768.0));
    float maximumHorizonTangent = -1.0e5;
    for (int stepIndex = 0; stepIndex < 8; ++stepIndex) {
        if (stepDistanceMeters > 240000.0) {
            break;
        }
        const int stepMinimumRing =
            stepDistanceMeters < 180.0 ? 0 : (stepDistanceMeters < 3000.0 ? 1 : (stepDistanceMeters < 48000.0 ? 2 : 3));
        bool sampleValid = false;
        float sampledSpacingMeters = 0.0;
        const float4 sampleValue = sampleHeightAndEmissionClipmap(
            heightEmissionClipmap, clipmap, chartMeters + lightChartStep * stepDistanceMeters,
            max(baseRingIndex, stepMinimumRing), sampleValid, sampledSpacingMeters);
        if (sampleValid) {
            const float sphericalDropMeters = 0.5 * stepDistanceMeters * stepDistanceMeters * inversePlanetRadius;
            const float biasMeters = 0.5 + 0.002 * stepDistanceMeters + 0.14 * sampledSpacingMeters;
            const float horizonTangent =
                (sampleValue.r - surfaceElevationMeters - sphericalDropMeters - biasMeters) / stepDistanceMeters;
            maximumHorizonTangent = max(maximumHorizonTangent, horizonTangent);
        }
        stepDistanceMeters *= 3.2;
    }
    if (maximumHorizonTangent <= -1.0e4) {
        return 1.0;
    }
    const float horizonAngleRadians = atan(maximumHorizonTangent);
    const float penumbraHalfAngleRadians = max(0.02, solarAngularRadiusRadians);
    return smoothstep(horizonAngleRadians - penumbraHalfAngleRadians,
                      horizonAngleRadians + penumbraHalfAngleRadians, lightElevationRadians);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= 128u || threadIdentifier.y >= 128u) {
        return;
    }

    const SurfaceClipmapBakeTexel texel = resolveSurfaceClipmapBakeTexel(bakeUniforms, threadIdentifier.xy);
    const float4 centerHeightEmission =
        heightEmissionClipmap.SampleLevel(float3(texel.centerTextureCoordinates, float(texel.ringIndex)), 0.0);
    float3 outgoingRadiance = max(centerHeightEmission.gba, float3(0.0));

    const float solarIrradianceScale = bakeUniforms.localSunDirectionAndIrradiance.w;
    const float lunarIrradianceScale = bakeUniforms.localMoonDirectionAndIrradiance.w;
    if (solarIrradianceScale > 1.0e-5 || lunarIrradianceScale > 1.0e-5) {
        const float3 encodedAlbedo =
            albedoClipmap.SampleLevel(float3(texel.centerTextureCoordinates, float(texel.ringIndex)), 0.0).rgb;
        const float3 matteAlbedo = encodedAlbedo * encodedAlbedo;
        const float centerElevationMeters = centerHeightEmission.r + texel.baseElevationMeters;
        const float inversePlanetRadius = 1.0 / max(texel.planetRadiusMeters, 1.0);
        const float3 radialUp =
            normalize(float3(texel.chartMeters.x * inversePlanetRadius, 1.0, texel.chartMeters.y * inversePlanetRadius));
        float3 eastTangent;
        float3 southTangent;
        buildSafeChartCurvedTangentBasis(radialUp, eastTangent, southTangent);

        // Central-difference height gradient (clamped inside active toroidal window so seam neighbors never wrap).
        const int neighborMinX = bakeUniforms.ringOriginAndIndex.x;
        const int neighborMaxX = neighborMinX + 127;
        const int neighborMinY = bakeUniforms.ringOriginAndIndex.y;
        const int neighborMaxY = neighborMinY + 127;
        const int westGridX = max(texel.gridX - 1, neighborMinX);
        const int eastGridX = min(texel.gridX + 1, neighborMaxX);
        const int northGridY = max(texel.gridY - 1, neighborMinY);
        const int southGridY = min(texel.gridY + 1, neighborMaxY);
        const float spanEastMeters = float(max(eastGridX - westGridX, 1)) * texel.spacingMeters;
        const float spanSouthMeters = float(max(southGridY - northGridY, 1)) * texel.spacingMeters;

        const float2 westTextureCoordinates =
            (float2(float(uint(westGridX) & 127u), float(texel.texelCoordinates.y)) + 0.5) * texel.inverseResolution;
        const float2 eastTextureCoordinates =
            (float2(float(uint(eastGridX) & 127u), float(texel.texelCoordinates.y)) + 0.5) * texel.inverseResolution;
        const float2 northTextureCoordinates =
            (float2(float(texel.texelCoordinates.x), float(uint(northGridY) & 127u)) + 0.5) * texel.inverseResolution;
        const float2 southTextureCoordinates =
            (float2(float(texel.texelCoordinates.x), float(uint(southGridY) & 127u)) + 0.5) * texel.inverseResolution;

        const float heightWest =
            heightEmissionClipmap.SampleLevel(float3(westTextureCoordinates, float(texel.ringIndex)), 0.0).r;
        const float heightEast =
            heightEmissionClipmap.SampleLevel(float3(eastTextureCoordinates, float(texel.ringIndex)), 0.0).r;
        const float heightNorth =
            heightEmissionClipmap.SampleLevel(float3(northTextureCoordinates, float(texel.ringIndex)), 0.0).r;
        const float heightSouth =
            heightEmissionClipmap.SampleLevel(float3(southTextureCoordinates, float(texel.ringIndex)), 0.0).r;
        const float slopeEast = (heightEast - heightWest) / spanEastMeters;
        const float slopeSouth = (heightSouth - heightNorth) / spanSouthMeters;
        const float3 terrainNormal = normalize(radialUp - eastTangent * slopeEast - southTangent * slopeSouth);

        float3 directDiffuseIrradiance = float3(0.0, 0.0, 0.0);
        if (solarIrradianceScale > 1.0e-5) {
            const float3 sunDirection = normalize(bakeUniforms.localSunDirectionAndIrradiance.xyz);
            const float sunCosine = saturate(dot(terrainNormal, sunDirection));
            // Smooth per-texel solar-disc horizon visibility across [horizon - solarAngularRadius, horizon + solarAngularRadius]
            // plus per-texel spherical Beer-Lambert atmospheric transmittance so sunlit mountain slopes across a terminator
            // stay warmly lit even when the observer stands on the night side.
            const float solarAngularRadiusRadians =
                bakeUniforms.atmosphericShellParameters.z > 1.0e-4 ? bakeUniforms.atmosphericShellParameters.z : 0.00465;
            const float texelRadiusMeters = max(texel.planetRadiusMeters + centerElevationMeters, 1.0);
            const float radiusRatio = min(texel.planetRadiusMeters / texelRadiusMeters, 1.0);
            const float horizonZenithCosine = -sqrt(max(0.0, 1.0 - radiusRatio * radiusRatio));
            const float transitionHalfWidth = radiusRatio * solarAngularRadiusRadians;
            const float solarZenithCosine = clamp(dot(radialUp, sunDirection), -1.0, 1.0);
            const float solarDiscHorizonVisibility = smoothstep(
                horizonZenithCosine - transitionHalfWidth, horizonZenithCosine + transitionHalfWidth, solarZenithCosine);
            if (sunCosine > 0.0 && solarDiscHorizonVisibility > 0.0) {
                const float coarseSunVisibility = evaluateCoarseHorizonVisibility(
                    bakeUniforms.surfaceClipmap, texel.chartMeters, centerElevationMeters, radialUp, sunDirection,
                    texel.planetRadiusMeters, texel.ringIndex, horizonZenithCosine, solarAngularRadiusRadians);
                if (coarseSunVisibility > 0.0) {
                    float3 directSunColor = float3(1.0, 1.0, 1.0);
                    if (bakeUniforms.atmosphericShellParameters.x > 0.0) {
                        const float safeScaleHeightMeters = max(bakeUniforms.atmosphericShellParameters.y, 1.0);
                        const float atmosphereRadiusMeters =
                            texel.planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
                        const UnpackedAtmosphericOptics unpackedOptics =
                            unpackAtmosphericOptics(bakeUniforms.atmosphericOptics);
                        const float texelAltitudeMeters = max(0.0, centerElevationMeters);
                        const float texelRayleighDensity = exp(-texelAltitudeMeters / safeScaleHeightMeters);
                        const float texelMieDensity =
                            exp(-texelAltitudeMeters / (safeScaleHeightMeters * unpackedOptics.mieScaleHeightRatio));
                        directSunColor = atmosphericShellSunTransmittance(
                            radialUp * texelRadiusMeters, texelRadiusMeters * texelRadiusMeters, texelRayleighDensity,
                            texelMieDensity, sunDirection, solarAngularRadiusRadians, texel.planetRadiusMeters,
                            atmosphereRadiusMeters, safeScaleHeightMeters, unpackedOptics.mieScaleHeightRatio,
                            unpackedOptics.physicalRayleigh, unpackedOptics.physicalMieAndAbsorption, false,
                            unpackedOptics.groundFogExtinctionPerMeter, unpackedOptics.groundFogScaleHeightMeters,
                            unpackedOptics.stratosphericOzoneColumnScale,
                            unpackedOptics.stratosphericOzoneCenterAltitudeMeters,
                            unpackedOptics.stratosphericOzoneHalfWidthMeters);
                        // Attenuate indirect terrain GI radiance smoothly under overcast cloud canopies (#624/#805).
                        const float cloudCoverage =
                            saturate(bakeUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.z);
                        const float overcastWeight = smoothstep(0.35, 0.96, cloudCoverage) *
                            smoothstep(0.0005, 0.0022,
                                       bakeUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.w);
                        if (overcastWeight > 1.0e-4) {
                            const float eddingtonTransmission = evaluateCloudOvercastDiffuseTransmission(
                                bakeUniforms.atmosphericOptics, max(solarZenithCosine, 0.0)
                            );
                            directSunColor *= lerp(1.0, eddingtonTransmission, overcastWeight);
                        }
                    }
                    directDiffuseIrradiance +=
                        directSunColor * (referenceSolarIrradianceOverPi * solarIrradianceScale * sunCosine *
                                          solarDiscHorizonVisibility * coarseSunVisibility);
                }
            }
        }
        if (lunarIrradianceScale > 1.0e-5) {
            const float3 moonDirection = normalize(bakeUniforms.localMoonDirectionAndIrradiance.xyz);
            const float moonHorizon = smoothstep(-0.02, 0.04, dot(radialUp, moonDirection));
            const float moonCosine = saturate(dot(terrainNormal, moonDirection));
            if (moonCosine > 0.0 && moonHorizon > 0.0) {
                const float texelRadiusMeters = max(texel.planetRadiusMeters + centerElevationMeters, 1.0);
                const float3 directMoonTransmittance = evaluateSurfaceAtmosphericDirectTransmittance(
                    radialUp * texelRadiusMeters, moonDirection, texel.planetRadiusMeters,
                    bakeUniforms.atmosphericShellParameters.y, bakeUniforms.atmosphericShellParameters.x, 0.0085,
                    bakeUniforms.atmosphericOptics);
                const float3 lunarLightColorTint = evaluateSurfaceLunarLightTintRgb(
                    bakeUniforms.atmosphericShellParameters.w, bakeUniforms.atmosphericShellParameters.x);
                directDiffuseIrradiance +=
                    lunarLightColorTint * directMoonTransmittance * (lunarIrradianceScale * moonHorizon * moonCosine);
            }
        }
        outgoingRadiance += matteAlbedo * directDiffuseIrradiance;
    }

    heightRadianceOutput[uint3(texel.texelCoordinates, 0u)] =
        float4(centerHeightEmission.r, min(outgoingRadiance, float3(maximumOutgoingHalfFloatRadiance)));
}
