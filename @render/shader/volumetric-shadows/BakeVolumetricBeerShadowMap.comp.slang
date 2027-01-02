// Cohesive 2-cascade 256x256x2 2-channel Exponential / Beer Volumetric Shadow Map compute baker (331 lines):
// raymarches from above the upper cloud deck downward along -lightDirection through Layer 1 (mid altocumulus/anvil),
// Layer 0 (low stratocumulus/cumulus/cumulonimbus + 3D GPU advected orographic clouds), and active VolumetricPlumes
// (smoke, volcanic ash, avalanche dust, spray) to encode (frontSurfaceLightDepth, totalOpticalDepth) in half2.
// References: Lokovic & Veach (SIGGRAPH 2000); Hillaire (2020); Schneider (2017, 2023) (docs/credits.md).
#include "planet-surface/VolumetricPlumeMedium.slang"
#include "volumetric-clouds/SampleVolumetricCloudAdvection.slang"
#include "volumetric-clouds/VolumetricCloudMidLayerCore.slang"
#include "volumetric-shadows/VolumetricShadowMapShared.slang"
#include "world/VolumetricCloudDensity.slang"

#ifdef DERIVEAN_DXIL
Sampler3D<half4> volumetricCloudShapeTexture : register(t0, space0) : register(s0, space0);
Sampler3D<half2> volumetricCloudAdvectionDensityVolume : register(t1, space0) : register(s1, space0);
RWByteAddressBuffer volumetricBeerShadowOutputBuffer : register(u0, space1);
ConstantBuffer<VolumetricBeerShadowBakeUniforms> bakeUniforms : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
ConstantBuffer<VolumetricBeerShadowBakeUniforms> bakeUniforms;
Sampler3D<half4> volumetricCloudShapeTexture;
Sampler3D<half2> volumetricCloudAdvectionDensityVolume;
RWStructuredBuffer<uint> volumetricBeerShadowOutputBuffer;
#endif

void storeBeerShadowWord(uint wordIndex, uint wordValue) {
#ifdef DERIVEAN_DXIL
    volumetricBeerShadowOutputBuffer.Store(wordIndex * 4u, wordValue);
#else
    volumetricBeerShadowOutputBuffer[wordIndex] = wordValue;
#endif
}

void storeHeaderVectorAt(uint vectorIndex, float4 vectorValue) {
    const uint baseWord = vectorIndex * 4u;
    storeBeerShadowWord(baseWord + 0u, asuint(vectorValue.x));
    storeBeerShadowWord(baseWord + 1u, asuint(vectorValue.y));
    storeBeerShadowWord(baseWord + 2u, asuint(vectorValue.z));
    storeBeerShadowWord(baseWord + 3u, asuint(vectorValue.w));
}

void writeSelfDescribingHeaderIfEligible(uint3 threadIdentifier) {
    if (threadIdentifier.z != 0u || threadIdentifier.y != 0u || threadIdentifier.x >= 16u) {
        return;
    }
    const VolumetricBeerShadowHeader header = bakeUniforms.header;
    if (threadIdentifier.x == 0u) {
        storeHeaderVectorAt(0u, header.lightRightWorldAndCascadeZeroHalfExtent);
    } else if (threadIdentifier.x == 1u) {
        storeHeaderVectorAt(1u, header.lightUpWorldAndCascadeOneHalfExtent);
    } else if (threadIdentifier.x == 2u) {
        storeHeaderVectorAt(2u, header.lightDirectionWorldAndActiveFlag);
    } else if (threadIdentifier.x == 3u) {
        storeHeaderVectorAt(3u, header.cascadeZeroOriginAndSpanMeters);
    } else if (threadIdentifier.x == 4u) {
        storeHeaderVectorAt(4u, header.cascadeOneOriginAndOvercastMetrics);
    } else if (threadIdentifier.x == 5u) {
        storeHeaderVectorAt(5u, header.chartEastWorldAndPlanetRadius);
    } else if (threadIdentifier.x == 6u) {
        storeHeaderVectorAt(6u, header.chartUpWorldAndCloudBaseAltitude);
    } else if (threadIdentifier.x == 7u) {
        storeHeaderVectorAt(7u, header.chartSouthWorldAndCloudTopAltitude);
    } else if (threadIdentifier.x == 8u) {
        storeHeaderVectorAt(8u, header.observerWorldPositionAndCloudCoverage);
    } else if (threadIdentifier.x == 9u) {
        storeHeaderVectorAt(9u, header.localObserverChartAndPlumeCount);
    } else if (threadIdentifier.x == 10u) {
        storeHeaderVectorAt(10u, header.terrainBounceMeanRadianceAndAlbedo);
    } else {
        storeHeaderVectorAt(threadIdentifier.x, float4(0.0, 0.0, 0.0, 0.0));
    }
}

void integratePlumeBeerOpticalDepthAlongSunRay(
    float3 rayOriginChartMeters, float3 marchDirectionChartUnit, float3 observerWorldPositionMeters,
    float3 lightDirectionWorldUnit, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld,
    uint activePlumeCount, inout float frontDepthMetersInOut, inout bool hasFrontDepthInOut,
    inout float totalOpticalDepthInOut
) {
    for (uint plumeIndex = 0u; plumeIndex < activePlumeCount; ++plumeIndex) {
        const uint baseIndex = plumeIndex * volumetricBeerShadowWordsPerPlume;
        const float4 centerAndRadius = bakeUniforms.packedPlumeWords[baseIndex + 0u];
        const float4 eastAndHeight = bakeUniforms.packedPlumeWords[baseIndex + 1u];
        const float4 upAndAge = bakeUniforms.packedPlumeWords[baseIndex + 2u];
        const float4 southAndLifetime = bakeUniforms.packedPlumeWords[baseIndex + 3u];
        const float4 thermalGravityAtmosphere = bakeUniforms.packedPlumeWords[baseIndex + 4u];
        const float4 albedoAndDensityScale = bakeUniforms.packedPlumeWords[baseIndex + 5u];
        const float4 kindAndSeedWords = bakeUniforms.packedPlumeWords[baseIndex + 6u];

        const uint plumeKind = asuint(kindAndSeedWords.x);
        const uint randomSeed = asuint(kindAndSeedWords.y);
        const float3 localEast = normalize(eastAndHeight.xyz);
        const float3 localUp = normalize(upAndAge.xyz);
        const float3 localSouth = normalize(southAndLifetime.xyz);

        float3 boxMinimumMeters = float3(0.0, 0.0, 0.0);
        float3 boxMaximumMeters = float3(0.0, 0.0, 0.0);
        computeVolumetricPlumeLocalBoxBounds(
            plumeKind, centerAndRadius.w, eastAndHeight.w, upAndAge.w, southAndLifetime.w, boxMinimumMeters,
            boxMaximumMeters
        );

        const float3 toOriginChart = rayOriginChartMeters - centerAndRadius.xyz;
        const float3 localOrigin =
            float3(dot(toOriginChart, localEast), dot(toOriginChart, localUp), dot(toOriginChart, localSouth));
        const float3 localDirection = float3(dot(marchDirectionChartUnit, localEast),
                                             dot(marchDirectionChartUnit, localUp),
                                             dot(marchDirectionChartUnit, localSouth));
        const float3 safeInverseDirection = float3(
            abs(localDirection.x) > 1.0e-6 ? (1.0 / localDirection.x) : 1.0e6,
            abs(localDirection.y) > 1.0e-6 ? (1.0 / localDirection.y) : 1.0e6,
            abs(localDirection.z) > 1.0e-6 ? (1.0 / localDirection.z) : 1.0e6
        );
        const float3 slabFirst = (boxMinimumMeters - localOrigin) * safeInverseDirection;
        const float3 slabSecond = (boxMaximumMeters - localOrigin) * safeInverseDirection;
        const float3 slabNear = min(slabFirst, slabSecond);
        const float3 slabFar = max(slabFirst, slabSecond);
        const float entryDistance = max(max(slabNear.x, slabNear.y), slabNear.z);
        const float exitDistance = min(min(slabFar.x, slabFar.y), slabFar.z);
        if (exitDistance <= entryDistance + 1.0e-3) {
            continue;
        }

        const float seedOffset = float(randomSeed & 65535u) * 0.00071;
        const PlumeEvaluationParameters parameters = preparePlumeEvaluationParameters(
            plumeKind, centerAndRadius.w, eastAndHeight.w, upAndAge.w, southAndLifetime.w,
            thermalGravityAtmosphere.x, thermalGravityAtmosphere.y, thermalGravityAtmosphere.z,
            thermalGravityAtmosphere.w, albedoAndDensityScale.w, seedOffset, boxMaximumMeters
        );

        static const int plumeShadowSteps = 6;
        const float stepMeters = (exitDistance - entryDistance) / float(plumeShadowSteps);
        for (int stepIndex = 0; stepIndex < plumeShadowSteps; ++stepIndex) {
            const float sampleDistance = entryDistance + (float(stepIndex) + 0.5) * stepMeters;
            const float3 localPoint = localOrigin + localDirection * sampleDistance;
            const PlumeMediumSample medium = evaluatePlumeMediumAtLocalPoint(localPoint, parameters, false);
            const float stepOpticalDepth = max(medium.dustExtinctionPerMeter, 0.0) * stepMeters;
            if (stepOpticalDepth > 1.0e-4) {
                totalOpticalDepthInOut += stepOpticalDepth;
                if (!hasFrontDepthInOut && totalOpticalDepthInOut >= 0.04) {
                    const float3 hitOffsetChart = rayOriginChartMeters + marchDirectionChartUnit * sampleDistance;
                    const float3 hitOffsetWorld = chartEastWorld * hitOffsetChart.x + chartUpWorld * hitOffsetChart.y +
                                                  chartSouthWorld * hitOffsetChart.z;
                    frontDepthMetersInOut = dot(hitOffsetWorld, lightDirectionWorldUnit);
                    hasFrontDepthInOut = true;
                }
            }
        }
    }
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= volumetricBeerShadowResolutionTexels ||
        threadIdentifier.y >= volumetricBeerShadowResolutionTexels ||
        threadIdentifier.z >= volumetricBeerShadowCascadeCount) {
        return;
    }

    writeSelfDescribingHeaderIfEligible(threadIdentifier);

    const VolumetricBeerShadowHeader header = bakeUniforms.header;
    const uint outputIndex = volumetricBeerShadowHeaderWordCount +
                             threadIdentifier.z * volumetricBeerShadowTexelsPerCascade +
                             threadIdentifier.y * volumetricBeerShadowResolutionTexels + threadIdentifier.x;
    if (header.lightDirectionWorldAndActiveFlag.w <= 0.5) {
        storeBeerShadowWord(outputIndex, packVolumetricBeerShadowTexel(volumetricBeerShadowNoOccluderQuarterMeters, 0.0));
        return;
    }

    const float3 lightRightWorldUnit = header.lightRightWorldAndCascadeZeroHalfExtent.xyz;
    const float3 lightUpWorldUnit = header.lightUpWorldAndCascadeOneHalfExtent.xyz;
    const float3 lightDirectionWorldUnit = header.lightDirectionWorldAndActiveFlag.xyz;
    const float3 observerWorldPositionMeters = header.observerWorldPositionAndCloudCoverage.xyz;
    const float planetRadiusMeters = max(header.chartEastWorldAndPlanetRadius.w, 1.0);
    const float cloudCoverage = saturate(header.observerWorldPositionAndCloudCoverage.w);

    const bool isCascadeZero = (threadIdentifier.z == 0u);
    const float cascadeHalfExtentMeters =
        isCascadeZero ? header.lightRightWorldAndCascadeZeroHalfExtent.w : header.lightUpWorldAndCascadeOneHalfExtent.w;
    const float2 cascadeOriginLightMeters =
        isCascadeZero ? header.cascadeZeroOriginAndSpanMeters.xy : header.cascadeOneOriginAndOvercastMetrics.xy;
    const float texelSizeMeters = (2.0 * cascadeHalfExtentMeters) / float(volumetricBeerShadowResolutionTexels);
    const float2 lightPlanePositionMeters =
        cascadeOriginLightMeters + (float2(threadIdentifier.xy) + float2(0.5, 0.5)) * texelSizeMeters;

    // Anchor ray on the light-space plane passing through observerDepth, then march downward from top -> bottom.
    const float observerLightX = dot(observerWorldPositionMeters, lightRightWorldUnit);
    const float observerLightY = dot(observerWorldPositionMeters, lightUpWorldUnit);
    const float3 rayPlaneAnchorWorldMeters =
        observerWorldPositionMeters +
        lightRightWorldUnit * (lightPlanePositionMeters.x - observerLightX) +
        lightUpWorldUnit * (lightPlanePositionMeters.y - observerLightY);

    float totalOpticalDepth = 0.0;
    float frontDepthMeters = volumetricBeerShadowNoOccluderQuarterMeters * volumetricBeerShadowDepthMetersFromQuarter;
    bool hasFrontDepth = false;

    const float cloudBaseAltitudeMeters = bakeUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.x;
    const float cloudThicknessMeters = max(bakeUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.y, 1.0);
    const float peakExtinctionPerMeter =
        max(bakeUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0) *
        smoothstep(0.0, 0.05, cloudCoverage);
    const float3 marchDirectionWorldUnit = -lightDirectionWorldUnit;

    if (cloudCoverage > 1.0e-4 && peakExtinctionPerMeter > 1.0e-8) {
        const MidLayerCloudShellGeometry midLayerGeometry = resolveMidLayerCloudShellGeometry(bakeUniforms.atmosphericOptics);
        const float upperMostAltitudeMeters =
            midLayerGeometry.active ? (midLayerGeometry.baseAltitudeMeters + midLayerGeometry.thicknessMeters)
                                    : (cloudBaseAltitudeMeters + cloudThicknessMeters);
        const float lowerMostAltitudeMeters = max(0.0, min(cloudBaseAltitudeMeters - 400.0, cloudBaseAltitudeMeters));

        // Intersect the downward sun ray with the spherical cloud volume [R + lower, R + upper].
        const float outerRadiusMeters = planetRadiusMeters + upperMostAltitudeMeters;
        const float innerRadiusMeters = planetRadiusMeters + lowerMostAltitudeMeters;
        const float anchorRadiusSquared = dot(rayPlaneAnchorWorldMeters, rayPlaneAnchorWorldMeters);
        const float projectionAlongMarch = dot(rayPlaneAnchorWorldMeters, marchDirectionWorldUnit);
        const float impactSquared = max(0.0, anchorRadiusSquared - projectionAlongMarch * projectionAlongMarch);
        const float outerDiscriminant = outerRadiusMeters * outerRadiusMeters - impactSquared;
        if (outerDiscriminant > 0.0) {
            const float outerHalfChord = sqrt(outerDiscriminant);
            const float innerDiscriminant = innerRadiusMeters * innerRadiusMeters - impactSquared;
            const float marchStartDistance = -projectionAlongMarch - outerHalfChord;
            const float marchEndDistance =
                (innerDiscriminant > 0.0) ? (-projectionAlongMarch - sqrt(innerDiscriminant))
                                          : (-projectionAlongMarch + outerHalfChord);
            const float spanMeters = clamp(marchEndDistance - marchStartDistance, 0.0, 28000.0);
            if (spanMeters > 10.0) {
                const float coverageThreshold = evaluateCloudCoverageThreshold(cloudCoverage);
                const int marchSteps = isCascadeZero ? 10 : 8;
                const float stepMeters = spanMeters / float(marchSteps);
                const float footprintMeters = max(texelSizeMeters * 1.4, stepMeters * 0.5);
                const float shadowMipLevel =
                    clamp(log2(max(footprintMeters / volumetricCloudShapeTexelMeters, 1.0)) + 0.35, 0.0, 4.0);

                for (int stepIndex = 0; stepIndex < marchSteps; ++stepIndex) {
                    const float rayDistance = marchStartDistance + (float(stepIndex) + 0.5) * stepMeters;
                    const float3 sampleWorldMeters = rayPlaneAnchorWorldMeters + marchDirectionWorldUnit * rayDistance;
                    const float sampleRadiusMeters = max(length(sampleWorldMeters), 1.0);
                    const float sampleAltitudeMeters = sampleRadiusMeters - planetRadiusMeters;
                    const float3 sampleUpUnit = sampleWorldMeters / sampleRadiusMeters;

                    float stepExtinctionPerMeter = 0.0;

                    // 1. Mid-troposphere altocumulus / altostratus / anvil layer (casts cloud-to-cloud shadows!).
                    if (midLayerGeometry.active && sampleAltitudeMeters >= midLayerGeometry.baseAltitudeMeters &&
                        sampleAltitudeMeters <= (midLayerGeometry.baseAltitudeMeters + midLayerGeometry.thicknessMeters)) {
                        const float midDensity = evaluateMidLayerCloudDensity3D(
                            volumetricCloudShapeTexture, sampleWorldMeters, sampleRadiusMeters, planetRadiusMeters,
                            midLayerGeometry, footprintMeters
                        );
                        stepExtinctionPerMeter += midDensity * midLayerGeometry.peakExtinctionPerMeter;
                    }

                    // 2. Low-troposphere stratocumulus / cumulus / cumulonimbus + 3D GPU advected orographic clouds.
                    const float heightFraction =
                        (sampleAltitudeMeters - cloudBaseAltitudeMeters) / max(cloudThicknessMeters, 1.0);
                    float localLowDensity = 0.0;
                    if (heightFraction > 1.0e-4 && heightFraction < 0.9999) {
                        const float shearAngle = 0.16 * sin(sampleUpUnit.y * 5.2);
                        const float cosineShear = cos(shearAngle);
                        const float sineShear = sin(shearAngle);
                        const float3 shearedUp = rotateDirectionAroundSpinAxis(sampleUpUnit, cosineShear, sineShear);
                        const float3 shearedPosition =
                            rotateDirectionAroundSpinAxis(sampleWorldMeters, cosineShear, sineShear);
                        const float macroField = sampleCloudMacroField(shearedUp);
                        localLowDensity = evaluateVolumetricCloudShadowDensity3D(
                            volumetricCloudShapeTexture, shearedPosition, shearedUp, macroField, heightFraction,
                            cloudCoverage, coverageThreshold, footprintMeters, stepMeters, shadowMipLevel,
                            float3(0.0, 0.0, 0.0), half(1.0h)
                        );
                    }
                    const AdvectedCloudFieldSample advectedSample = sampleVolumetricCloudAdvectionAtWorldPosition(
                        volumetricCloudAdvectionDensityVolume, bakeUniforms.advectionSampling, sampleWorldMeters,
                        sampleAltitudeMeters
                    );
                    if (advectedSample.domainWeight > 1.0e-4) {
                        const float carveMultiplier =
                            saturate(1.0 + min(advectedSample.updraftAndCarveSignal, 0.0) * 1.15);
                        localLowDensity =
                            saturate(localLowDensity * carveMultiplier + advectedSample.orographicAndImpulseDensity * 0.92);
                    }
                    stepExtinctionPerMeter += localLowDensity * peakExtinctionPerMeter;

                    const float stepOpticalDepth = stepExtinctionPerMeter * stepMeters;
                    if (stepOpticalDepth > 1.0e-4) {
                        totalOpticalDepth += stepOpticalDepth;
                        if (!hasFrontDepth && totalOpticalDepth >= 0.04) {
                            frontDepthMeters =
                                dot(sampleWorldMeters - observerWorldPositionMeters, lightDirectionWorldUnit);
                            hasFrontDepth = true;
                        }
                        if (totalOpticalDepth >= 24.0) {
                            break;
                        }
                    }
                }
            }
        }
    }

    // 3. Active VolumetricPlumes (smoke, volcanic ash, avalanche dust, spray) integrated directly into Cascade 0!
    const uint activePlumeCount =
        min(uint(max(header.localObserverChartAndPlumeCount.w, 0.0) + 0.5), volumetricBeerShadowMaximumPlumes);
    if (isCascadeZero && activePlumeCount > 0u) {
        const float3 chartEastWorld = header.chartEastWorldAndPlanetRadius.xyz;
        const float3 chartUpWorld = header.chartUpWorldAndCloudBaseAltitude.xyz;
        const float3 chartSouthWorld = header.chartSouthWorldAndCloudTopAltitude.xyz;
        const float3 anchorOffsetWorld = rayPlaneAnchorWorldMeters - observerWorldPositionMeters;
        const float3 rayOriginChartMeters = float3(
            dot(anchorOffsetWorld, chartEastWorld),
            dot(anchorOffsetWorld, chartUpWorld),
            dot(anchorOffsetWorld, chartSouthWorld)
        );
        const float3 marchDirectionChartUnit = normalize(float3(
            dot(marchDirectionWorldUnit, chartEastWorld),
            dot(marchDirectionWorldUnit, chartUpWorld),
            dot(marchDirectionWorldUnit, chartSouthWorld)
        ));
        integratePlumeBeerOpticalDepthAlongSunRay(
            rayOriginChartMeters, marchDirectionChartUnit, observerWorldPositionMeters, lightDirectionWorldUnit,
            chartEastWorld, chartUpWorld, chartSouthWorld, activePlumeCount, frontDepthMeters, hasFrontDepth,
            totalOpticalDepth
        );
    }

    const float encodedFrontDepthQuarterMeters =
        hasFrontDepth ? (frontDepthMeters * volumetricBeerShadowDepthQuarterMetersScale)
                      : volumetricBeerShadowNoOccluderQuarterMeters;
    storeBeerShadowWord(outputIndex, packVolumetricBeerShadowTexel(encodedFrontDepthQuarterMeters, totalOpticalDepth));
}
