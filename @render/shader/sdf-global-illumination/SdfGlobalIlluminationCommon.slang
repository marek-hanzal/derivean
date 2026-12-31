// Shared Band A (0..142 m) 1-bounce 3D SDF cone-traced global illumination uniforms, Duff (2017) orthonormal basis,
// compact guide normal+depth packing, and multi-scale Sparse SDF + SurfaceLightingClipmap cone integrator.
// References: Crassin et al. (2011); Evans (2015); Wright (2015); Duff et al. (2017) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceClipmapSampling.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

static const uint sdfGlobalIlluminationFlagTemporalActive = 1u;
static const uint sdfGlobalIlluminationFlagResetHistory = 2u;
static const uint sdfGlobalIlluminationFlagHasClipmapRadiance = 4u;
static const uint sdfGlobalIlluminationFlagHasThermalEmission = 8u;
static const float sdfGlobalIlluminationMaximumSafeRadiance = 60000.0;

// Matches C++ SdfGlobalIlluminationUniforms (96 bytes, 6 x 16B std140).
struct SdfGlobalIlluminationUniforms {
    // x: halfWidthPixels, y: halfHeightPixels, z: frameSequenceIndex, w: flags.
    uint4 halfDimensionsAndFlags;
    // x: minimumActiveHalfX, y: minimumActiveHalfY, z: maximumActiveHalfX (inclusive), w: maximumActiveHalfY (inclusive).
    uint4 activeHalfViewportBounds;
    // x: inverseHalfWidth, y: inverseHalfHeight, z: accumulatedHistoryFrameCount, w: bandAMaximumDistanceMeters.
    float4 inverseHalfSizeAndParameters;
    // x: maximumConeReachMeters, y: coneTangentHalfAperture, z: temporalMinimumBlendWeight, w: reserved.
    float4 coneTracingParameters;
    // xy: motion-vector full-target UV to half-resolution UV scale, zw: inverse full-target width and height.
    float4 motionVectorScaleAndInverseTargetSize;
    // Row 3 of previousUnjitteredViewProjectionInCurrentChart: dot(xyz, eyeRelativeChartMeters) + w equals
    // expected previous-frame opaque linear depth in meters (chart re-anchor invariant).
    float4 previousClipDepthRow;
};

float3 sanitizeSdfGlobalIlluminationRadiance(float3 radiance) {
    const float3 finiteRadiance = select(isfinite(radiance), radiance, float3(0.0, 0.0, 0.0));
    return clamp(finiteRadiance, float3(0.0, 0.0, 0.0),
                 float3(sdfGlobalIlluminationMaximumSafeRadiance, sdfGlobalIlluminationMaximumSafeRadiance,
                        sdfGlobalIlluminationMaximumSafeRadiance));
}

bool isSdfGlobalIlluminationChannel(uint channelIdentifier) {
    return channelIdentifier == visibilityChannelSparseSignedDistanceField ||
           channelIdentifier == visibilityChannelThreeDimensionalSurfel ||
           channelIdentifier == visibilityChannelGpuTerrainMeshlet;
}

// Branchless world-locked orthonormal basis (Duff et al. 2017; docs/credits.md) with zero camera dependence.
void buildDuffOrthonormalBasis(float3 unitNormal, out float3 tangentOut, out float3 bitangentOut) {
    const float signZ = unitNormal.z >= 0.0 ? 1.0 : -1.0;
    const float coefficientA = -1.0 / (signZ + unitNormal.z);
    const float coefficientB = unitNormal.x * unitNormal.y * coefficientA;
    tangentOut = float3(1.0 + signZ * unitNormal.x * unitNormal.x * coefficientA, signZ * coefficientB,
                        -signZ * unitNormal.x);
    bitangentOut = float3(coefficientB, signZ + unitNormal.y * unitNormal.y * coefficientA, -unitNormal.y);
}

// Interleaved gradient noise (Jimenez 2014; docs/credits.md) for half-resolution spatiotemporal cone rotation.
float evaluateSdfGlobalIlluminationInterleavedGradientNoise(uint2 halfPixelCoordinate) {
    return frac(52.9829189 * frac(dot(float2(halfPixelCoordinate), float2(0.06711056, 0.00583715))));
}

uint packSdfGuideNormalAndDepthUint(float3 unitNormal, float linearDepthMeters) {
    const float componentAbsoluteSum = abs(unitNormal.x) + abs(unitNormal.y) + abs(unitNormal.z);
    float3 projected = componentAbsoluteSum > 1.0e-7 ? (unitNormal / componentAbsoluteSum) : float3(0.0, 1.0, 0.0);
    float2 octahedral = projected.xz;
    if (projected.y < 0.0) {
        octahedral = (1.0 - abs(octahedral.yx)) *
                     float2(octahedral.x >= 0.0 ? 1.0 : -1.0, octahedral.y >= 0.0 ? 1.0 : -1.0);
    }
    const int2 quantizedNormal = int2(round(clamp(octahedral, float2(-1.0, -1.0), float2(1.0, 1.0)) * 127.0));
    const uint halfDepth = f32tof16(clamp(linearDepthMeters, 0.0, 65000.0)) & 0xFFFFu;
    return (uint(quantizedNormal.x) & 0xFFu) | ((uint(quantizedNormal.y) & 0xFFu) << 8u) | (halfDepth << 16u);
}

void unpackSdfGuideNormalAndDepthUint(uint packedGuide, out float3 unitNormalOut, out float linearDepthMetersOut) {
    const int signedX = (int(packedGuide << 24u)) >> 24;
    const int signedZ = (int(packedGuide << 16u)) >> 24;
    const float2 octahedral =
        clamp(float2(float(signedX), float(signedZ)) * (1.0 / 127.0), float2(-1.0, -1.0), float2(1.0, 1.0));
    float3 normal = float3(octahedral.x, 1.0 - abs(octahedral.x) - abs(octahedral.y), octahedral.y);
    if (normal.y < 0.0) {
        const float2 folded =
            (1.0 - abs(normal.zx)) * float2(normal.x >= 0.0 ? 1.0 : -1.0, normal.z >= 0.0 ? 1.0 : -1.0);
        normal.x = folded.x;
        normal.z = folded.y;
    }
    unitNormalOut = normalize(normal);
    linearDepthMetersOut = f16tof32((packedGuide >> 16u) & 0xFFFFu);
}

void resolveDominantLightDirectionChartUnit(
    float4 localEclipseSunCenterAndRadius, float3 localSunDirectionUnit, float solarIrradianceScale,
    float4 localMoonDirectionAndIrradianceScale, float3 planetCenteredPosition, float3 radialUpUnit,
    float3 localEastTangentUnit, float3 localSouthTangentUnit, out float3 dominantLightChartUnitOut,
    out bool hasDominantDirectLightOut
) {
    const bool hasSolarDisc = localEclipseSunCenterAndRadius.w > 0.0;
    const float3 toSun = localEclipseSunCenterAndRadius.xyz - planetCenteredPosition;
    const float3 sunDirectionUnit = hasSolarDisc ? normalize(toSun) : localSunDirectionUnit;
    const float lunarIrradianceScale = localMoonDirectionAndIrradianceScale.w;
    const float moonDirectionLength = length(localMoonDirectionAndIrradianceScale.xyz);
    const bool sunDominant = solarIrradianceScale > 1.0e-5 && dot(radialUpUnit, sunDirectionUnit) > -0.05;
    const bool moonDominant =
        !sunDominant && lunarIrradianceScale > 1.0e-5 && moonDirectionLength > 1.0e-5 &&
        dot(radialUpUnit, localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength) > -0.05;
    const float3 dominantLightUnit = sunDominant
        ? sunDirectionUnit
        : (moonDominant ? (localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength) : float3(0.0, 1.0, 0.0));
    dominantLightChartUnitOut =
        normalize(float3(dot(dominantLightUnit, localEastTangentUnit), dot(dominantLightUnit, radialUpUnit),
                         dot(dominantLightUnit, localSouthTangentUnit)));
    hasDominantDirectLightOut = sunDominant || moonDominant;
}

float resolveSparseSdfQueryDistanceMeters(SparseSdfRingQuery query) {
    if (query.slotIndex == sparseSdfBrickSolidInteriorSentinel) {
        return -query.brickEdgeMeters * 0.5;
    }
    if (query.slotIndex == sparseSdfBrickEmptyAirSentinel ||
        query.slotIndex == sparseSdfBrickUnbakedHeightfieldSentinel) {
        return query.brickEdgeMeters * 0.75;
    }
    return query.signedDistanceMeters;
}

// Traces one cosine-weighted diffuse cone through the 4-ring Sparse SDF Brick Pool (Ring >= 1 for L1 coherence)
// and samples outgoing reflected + emissive surface radiance from SurfaceLightingClipmap with 1-tap directional
// SDF sun-facing validation to block light leaking through overhangs, natural rock arches, and thin walls.
void evaluateSingleSdfGlobalIlluminationCone(
    SparseSdfGridUniforms grid, SurfaceClipmapUniforms surfaceClipmap, Sampler3D sparseSdfBrickAtlas,
    Texture3D<uint> sparseSdfIndirectionClipmap, Sampler2DArray surfaceClipmapHeightRadianceTexture,
    Sampler2DArray surfaceClipmapHeightEmissionTexture, float3 originChartMeters, float3 coneDirectionChartUnit,
    float3 dominantLightDirectionChartUnit, bool hasDominantDirectLight, bool hasClipmapRadiance,
    bool hasThermalEmission, uint baseMinimumRingIndex, float coneTangentHalfAperture, float startDistanceMeters,
    float maximumReachMeters, inout SparseSdfIndirectionCache indirectionCacheInOut, out float coneTransmittanceOut,
    out float3 coneBounceRadianceOut
) {
    const bool hasBrickVerticalBounds = grid.activeBrickVerticalBoundsAndLapseRate.z > 0.5;
    const float maximumActiveBrickY = grid.activeBrickVerticalBoundsAndLapseRate.y;

    float rayDistanceMeters = startDistanceMeters;
    float coneTransmittance = 1.0;
    float3 coneBounceRadiance = float3(0.0, 0.0, 0.0);

    [loop]
    for (uint stepIndex = 0u; stepIndex < 4u; ++stepIndex) {
        if (rayDistanceMeters >= maximumReachMeters) {
            break;
        }
        const float coneRadiusMeters = max(rayDistanceMeters * coneTangentHalfAperture, 0.32);
        const float3 samplePointChartMeters = originChartMeters + coneDirectionChartUnit * rayDistanceMeters;
        if (hasBrickVerticalBounds && samplePointChartMeters.y > maximumActiveBrickY + coneRadiusMeters) {
            break;
        }

        const uint coneScaleRing = coneRadiusMeters > 1.35 ? 3u : (coneRadiusMeters > 0.55 ? 2u : baseMinimumRingIndex);
        const uint minimumRing = coneScaleRing >= 3u ? 3u : max(resolveFirstCandidateSparseSdfRing(grid, samplePointChartMeters), coneScaleRing);
        const SparseSdfRingQuery query = sampleSparseSdfBrickPoolFastNoBorderBlend(
            grid, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, samplePointChartMeters, minimumRing,
            indirectionCacheInOut);
        if (!query.valid) {
            break;
        }
        if (query.slotIndex == sparseSdfBrickEmptyAirSentinel ||
            query.slotIndex == sparseSdfBrickUnbakedHeightfieldSentinel) {
            rayDistanceMeters += clamp(max(coneRadiusMeters * 1.45, query.brickEdgeMeters * 0.65), 1.20, 12.0);
            continue;
        }

        const bool isSolidInterior = query.slotIndex == sparseSdfBrickSolidInteriorSentinel;
        const float signedDistanceMeters = isSolidInterior ? (-coneRadiusMeters) : query.signedDistanceMeters;
        const float stepCoverage =
            saturate((coneRadiusMeters - signedDistanceMeters) / max(1.35 * coneRadiusMeters, 0.25));
        if (stepCoverage > 0.04) {
            const float effectiveAlpha = coneTransmittance * stepCoverage;
            float3 stepRadiance = float3(0.0, 0.0, 0.0);
            if (hasClipmapRadiance && effectiveAlpha > 0.06) {
                const float3 surfaceHitChartMeters =
                    samplePointChartMeters +
                    coneDirectionChartUnit * clamp(signedDistanceMeters, -coneRadiusMeters * 0.5, coneRadiusMeters * 0.85);
                const float wallNudgeMeters = clamp(0.5 * coneRadiusMeters, 0.8, 2.5);
                const float2 radianceLookupXZ =
                    surfaceHitChartMeters.xz + coneDirectionChartUnit.xz * wallNudgeMeters;
                bool clipmapValid = false;
                float unusedSpacingMeters = 0.0;
                const float4 radianceSample = sampleHeightAndEmissionClipmap(
                    surfaceClipmapHeightRadianceTexture, surfaceClipmap, radianceLookupXZ, 0, clipmapValid,
                    unusedSpacingMeters);
                if (clipmapValid && (radianceSample.g + radianceSample.b + radianceSample.a) > 1.0e-5) {
                    const float clipmapElevationMeters = radianceSample.r;
                    float3 emissiveOutgoing = float3(0.0, 0.0, 0.0);
                    if (hasThermalEmission) {
                        bool emissionValid = false;
                        const float4 emissionSample = sampleHeightAndEmissionClipmap(
                            surfaceClipmapHeightEmissionTexture, surfaceClipmap, radianceLookupXZ, 0, emissionValid,
                            unusedSpacingMeters);
                        if (emissionValid) {
                            emissiveOutgoing = max(emissionSample.gba, float3(0.0, 0.0, 0.0));
                        }
                    }
                    const float3 reflectedOutgoing =
                        max(radianceSample.gba - emissiveOutgoing, float3(0.0, 0.0, 0.0));

                    float surfaceLightExposure = 1.0;
                    if (hasDominantDirectLight &&
                        (reflectedOutgoing.r + reflectedOutgoing.g + reflectedOutgoing.b) > 1.0e-5) {
                        if (isSolidInterior && coneDirectionChartUnit.y > 0.30 &&
                            surfaceHitChartMeters.y < clipmapElevationMeters - 1.5) {
                            surfaceLightExposure = 0.0;
                        } else {
                            const float probeOffsetMeters = clamp(query.voxelSizeMeters * 1.25, 0.45, 1.25);
                            const float3 probeBasePoint = isSolidInterior
                                ? (samplePointChartMeters - coneDirectionChartUnit * min(coneRadiusMeters, 1.25))
                                : samplePointChartMeters;
                            const float baseSignedDistanceMeters = isSolidInterior ? 0.0 : signedDistanceMeters;
                            const SparseSdfRingQuery lightProbe = sampleSparseSdfBrickPoolFastNoBorderBlend(
                                grid, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap,
                                probeBasePoint + dominantLightDirectionChartUnit * probeOffsetMeters, query.ringIndex,
                                indirectionCacheInOut);
                            if (lightProbe.valid) {
                                if (lightProbe.slotIndex == sparseSdfBrickSolidInteriorSentinel) {
                                    surfaceLightExposure = 0.0;
                                } else {
                                    const float probeSignedDistanceMeters =
                                        resolveSparseSdfQueryDistanceMeters(lightProbe);
                                    const float directionalSlope =
                                        (probeSignedDistanceMeters - baseSignedDistanceMeters) / probeOffsetMeters;
                                    surfaceLightExposure = smoothstep(-0.08, 0.22, directionalSlope);
                                }
                            }
                        }
                    }
                    stepRadiance = sanitizeSdfGlobalIlluminationRadiance(
                        emissiveOutgoing + reflectedOutgoing * surfaceLightExposure);
                }
            }
            coneBounceRadiance += stepRadiance * effectiveAlpha;
            coneTransmittance *= (1.0 - stepCoverage);
            if (coneTransmittance < 0.08) {
                coneTransmittance = 0.0;
                break;
            }
        }
        // Advance by full cone diameter (Crassin et al. 2011) so 4-step cones span wide chasms in 1-Lipschitz SDFs.
        rayDistanceMeters += clamp(max(signedDistanceMeters * 0.95, coneRadiusMeters * 2.25), 1.20, 12.0);
    }

    coneTransmittanceOut = saturate(coneTransmittance);
    coneBounceRadianceOut = sanitizeSdfGlobalIlluminationRadiance(coneBounceRadiance);
}
