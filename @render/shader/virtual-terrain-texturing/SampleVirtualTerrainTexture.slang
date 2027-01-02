// Zero-copy 1-fetch-per-atlas Sparse Virtual Terrain Texture sampling helper for DeferredTerrainMatterShading.slang:
// reads only compact L1-cached header/page fields (zero struct stack copies, zero full ResolvedTerrainMatterInputs
// unpacking on warm hits!), walks up to 2 coarser resident mip levels when finest pages are streaming, performs
// hardware bilinear sampling inside 4-px border-padded 128x128 physical tiles (zero tile seams), reconstructs world
// perturbed normals via the shared canonical tangent basis + Toksvig grazing clamp, and falls back seamlessly to
// analytic shading on misses, sheer cliffs, or extreme macro zoom.
#pragma once

#include "contact-shadows/ContactShadowsCommon.slang"
#include "virtual-terrain-texturing/EvaluateVirtualTerrainMaterialCore.slang"
#include "virtual-terrain-texturing/VirtualTerrainTexturingShared.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "world/OctahedralNormalEncoding.slang"

bool trySampleVirtualTerrainAtlasLevel(
    VirtualTerrainStateReadBuffer stateBuffer, VirtualTerrainPageTableReadBuffer pageTableBuffer,
    Sampler2D<half4> albedoRoughnessAtlasTexture, Sampler2D<half4> normalDetailAtlasTexture, float levelZeroTexelMeters,
    float2 inverseAtlasExtentTexels, int clipmapLevel, float2 chartEastSouthMeters, out half4 albedoRoughnessOut,
    out half4 normalDetailOut
) {
    const float inversePageMeters = computeVirtualTerrainLevelInversePageMeters(levelZeroTexelMeters, clipmapLevel);
    const float2 scaledChart = chartEastSouthMeters * inversePageMeters;
    const int2 globalPage = int2(floor(scaledChart));
    const int2 minimumWindowPage = loadVirtualTerrainClipmapMinimumPage(stateBuffer, clipmapLevel);
    if (!isVirtualTerrainPageInsideWindow(globalPage, minimumWindowPage, 0)) {
        albedoRoughnessOut = half4(0.0h, 0.0h, 0.0h, 0.0h);
        normalDetailOut = half4(0.5h, 0.5h, 1.0h, 0.0h);
        return false;
    }

    const uint slotIndex = computeVirtualTerrainSlotIndex(uint(clipmapLevel), globalPage);
    const uint entry = loadVirtualTerrainPageTableEntry(pageTableBuffer, slotIndex);
    const uint requiredFlags = virtualTerrainFlagAllocated | virtualTerrainFlagResident;
    if ((entry & requiredFlags) != requiredFlags) {
        albedoRoughnessOut = half4(0.0h, 0.0h, 0.0h, 0.0h);
        normalDetailOut = half4(0.5h, 0.5h, 1.0h, 0.0h);
        return false;
    }

    const uint physicalPageIndex = entry & virtualTerrainPhysicalPageIndexMask;
    const float2 localNormalizedPageCoordinate = scaledChart - float2(globalPage);
    const float2 atlasCoordinate = computeVirtualTerrainPhysicalAtlasCoordinate(
        physicalPageIndex, localNormalizedPageCoordinate, inverseAtlasExtentTexels);
    albedoRoughnessOut = albedoRoughnessAtlasTexture.SampleLevel(atlasCoordinate, 0.0);
    normalDetailOut = normalDetailAtlasTexture.SampleLevel(atlasCoordinate, 0.0);
    return true;
}

// Shared packed-atlas material decoder for both general SVT lookups and primary-resident FastVirtualTerrain tiles.
VolumetricMatterShadingResult finalizeVirtualTerrainMaterialFromPackedSamples(
    half4 packedAlbedoRoughness, half4 packedNormalDetail, ProceduralPbrCacheUniforms cacheUniforms,
    ResolvedSurfaceSample sample, float3 materialCoordinatesMeters, float3 surfaceNormalUnit, float3 radialUpUnit,
    float3 viewDirectionUnit, float3 sunDirectionUnit, float eyeDistanceMeters, float isotropicFootprintMeters,
    uint4 surfaceGrid, bool evaluateMicroGlint
) {
    const float3 linearAlbedoRgb =
        float3(min(packedAlbedoRoughness.rgb * packedAlbedoRoughness.rgb, half3(0.98h, 0.98h, 0.98h)));
    const float resolvedRoughness = float(clamp(packedAlbedoRoughness.a, half(0.10h), half(0.97h)));
    const float resolvedCavityOcclusion =
        float(clamp(half(0.5h) + half(0.5h) * packedNormalDetail.b, half(0.84h), half(1.0h)));
    const float effectiveFilmWetness = float(saturate(packedNormalDetail.a));

    const float3 tangentPerturbedNormal = float3(decodeOctahedralNormalUnorm8x2Half(packedNormalDetail.rg));
    const float2 tangentSlope = -tangentPerturbedNormal.xz / max(tangentPerturbedNormal.y, 0.35);

    float3 eastTangentUnit;
    float3 southTangentUnit;
    buildSafeChartCurvedTangentBasis(radialUpUnit, eastTangentUnit, southTangentUnit);
    const float3 surfaceNormalChartUnit = float3(
        dot(surfaceNormalUnit, eastTangentUnit), dot(surfaceNormalUnit, radialUpUnit),
        dot(surfaceNormalUnit, southTangentUnit));
    float3 tangentChartUnit = float3(1.0, 0.0, 0.0);
    float3 bitangentChartUnit = float3(0.0, 0.0, 1.0);
    buildCanonicalChartNormalTangentBasis(surfaceNormalChartUnit, tangentChartUnit, bitangentChartUnit);
    const float3 tangentGradientChart = tangentChartUnit * tangentSlope.x + bitangentChartUnit * tangentSlope.y;
    const float3 rawTangentGradientWorld =
        tangentGradientChart.x * eastTangentUnit + tangentGradientChart.y * radialUpUnit +
        tangentGradientChart.z * southTangentUnit;

    float3 perturbedNormalUnit = surfaceNormalUnit;
    float grazingNormalVariance = 0.0;
    applyGrazingAntialiasedTangentGradientPerturbation(
        rawTangentGradientWorld, surfaceNormalUnit, viewDirectionUnit, sunDirectionUnit, isotropicFootprintMeters,
        perturbedNormalUnit, grazingNormalVariance);

    uint primaryMatterClass = 0u;
    uint secondaryMatterClass = 0u;
    float secondaryMatterBlend = 0.0;
    unpackResolvedMatterClassesAndBlend(sample.word1.z, primaryMatterClass, secondaryMatterClass, secondaryMatterBlend);
    const uint clampedPrimaryClass = min(primaryMatterClass, proceduralPbrMatterClassCount - 1u);
    const uint clampedSecondaryClass = min(secondaryMatterClass, proceduralPbrMatterClassCount - 1u);
    const float clampedBlend = saturate(secondaryMatterBlend);
    const SurfaceMatterOpticalRow primaryRow = lookupSurfaceMatterOpticalRow(clampedPrimaryClass);
    const SurfaceMatterOpticalRow secondaryRow = lookupSurfaceMatterOpticalRow(clampedSecondaryClass);
    const float4 primaryOptics = cacheUniforms.matterClassOpticalModulation[clampedPrimaryClass];
    const float4 secondaryOptics = cacheUniforms.matterClassOpticalModulation[clampedSecondaryClass];
    const float velvetWeight = lerp(primaryOptics.z, secondaryOptics.z, clampedBlend);
    const float crystalSparkleStrength = lerp(primaryOptics.w, secondaryOptics.w, clampedBlend);
    const float bedrockWeight = saturate(lerp(evaluateOpticalRowBedrockIndicator(primaryRow),
                                              evaluateOpticalRowBedrockIndicator(secondaryRow), clampedBlend));
    const float snowIceCover =
        saturate(lerp(primaryRow.cryosphereCoverFlag, secondaryRow.cryosphereCoverFlag, clampedBlend));
    const float resolvedMetallic =
        saturate(lerp(primaryRow.metallic, secondaryRow.metallic, clampedBlend) * (1.0 - snowIceCover) *
                 (1.0 - velvetWeight));

    float physicalMicroGlint = 0.0;
    if (evaluateMicroGlint) {
        const float surfaceTemperatureKelvin = f16tof32(sample.word0.w & 0xFFFFu);
        const float moltenPlateWeight = ((sample.word0.w >> 24u) & 1u) != 0u ? 1.0 : 0.0;
        physicalMicroGlint = evaluatePhysicalSurfaceMicroGlint(
            materialCoordinatesMeters, surfaceGrid, perturbedNormalUnit, eastTangentUnit, radialUpUnit, southTangentUnit,
            viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters, isotropicFootprintMeters,
            max(snowIceCover, crystalSparkleStrength * 0.45), effectiveFilmWetness, velvetWeight,
            surfaceTemperatureKelvin, moltenPlateWeight);
    }

    VolumetricMatterShadingResult shadingResult;
    shadingResult.albedoRgb = linearAlbedoRgb;
    shadingResult.perturbedNormalUnit = perturbedNormalUnit;
    shadingResult.resolvedOpticalChannels =
        float4(resolvedRoughness, effectiveFilmWetness, bedrockWeight, snowIceCover);
    shadingResult.unresolvedNormalVariance = grazingNormalVariance;
    shadingResult.snowCrystalSparkle = physicalMicroGlint;
    shadingResult.cavityAmbientOcclusion = resolvedCavityOcclusion;
    shadingResult.directHeightMicroShadow = lerp(0.92, 1.0, saturate((resolvedCavityOcclusion - 0.84) / 0.16));
    shadingResult.vegetationVelvetWeight = velvetWeight;
    shadingResult.metallic = resolvedMetallic;
    return shadingResult;
}

// Samples cached Sparse Virtual Terrain Texture atlases directly from compact ResolvedSurfaceSample words (1 bilinear
// fetch per atlas on warm hits, zero struct copies). Returns true and sets virtualTerrainBlendWeightOut in (0..1] on
// a resident hit, or false to fall back seamlessly to analytic shading.
bool trySampleVirtualTerrainMaterialDirect(
    VirtualTerrainStateReadBuffer stateBuffer, VirtualTerrainPageTableReadBuffer pageTableBuffer,
    Sampler2D<half4> albedoRoughnessAtlasTexture, Sampler2D<half4> normalDetailAtlasTexture,
    ProceduralPbrCacheUniforms cacheUniforms, ResolvedSurfaceSample sample, float3 materialCoordinatesMeters,
    float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float eyeDistanceMeters, uint4 surfaceGrid, out VolumetricMatterShadingResult shadingResultOut,
    out float virtualTerrainBlendWeightOut
) {
    shadingResultOut = (VolumetricMatterShadingResult)0;
    virtualTerrainBlendWeightOut = 0.0;

    const float4 atlasMetricsAndActiveFlag = loadVirtualTerrainAtlasMetricsAndActiveFlag(stateBuffer);
    if (atlasMetricsAndActiveFlag.w < 0.5) {
        return false;
    }
    const float4 observerChartAndRange = loadVirtualTerrainObserverChartAndRange(stateBuffer);
    if (eyeDistanceMeters >= observerChartAndRange.w) {
        return false;
    }

    const float upwardCosine = dot(surfaceNormalUnit, radialUpUnit);
    if (upwardCosine < virtualTerrainMinimumUpwardCosine) {
        return false;
    }
    const float2 horizontalAndVerticalFootprint = unpackHalf2Words(sample.word1.x);
    const float normalUpAbs = max(abs(upwardCosine), 0.18);
    const float normalHorizontalAbs = max(sqrt(max(1.0 - normalUpAbs * normalUpAbs, 0.0)), 0.18);
    const float isotropicFootprintMeters = clamp(
        horizontalAndVerticalFootprint.x < 63.5
            ? (horizontalAndVerticalFootprint.x * normalUpAbs)
            : (horizontalAndVerticalFootprint.y * normalHorizontalAbs),
        1.0e-3, 64.0);
    if (isotropicFootprintMeters < virtualTerrainMinimumFootprintMeters) {
        return false;
    }

    int2 primaryGlobalPage = int2(0, 0);
    float coarseCrossFadeWeight = 0.0;
    const int optimalLevel = resolveVirtualTerrainClipmapLevelFromBuffer(
        stateBuffer, observerChartAndRange, materialCoordinatesMeters.xz, isotropicFootprintMeters, primaryGlobalPage,
        coarseCrossFadeWeight);
    if (optimalLevel < 0) {
        return false;
    }

    const float levelZeroTexelMeters = max(observerChartAndRange.z, 1.0e-4);
    const float2 inverseAtlasExtentTexels = atlasMetricsAndActiveFlag.xy;
    int resolvedLevel = -1;
    half4 packedAlbedoRoughness = half4(0.0h, 0.0h, 0.0h, 0.0h);
    half4 packedNormalDetail = half4(0.5h, 0.5h, 1.0h, 0.0h);

    const uint primarySlotIndex = computeVirtualTerrainSlotIndex(uint(optimalLevel), primaryGlobalPage);
    const uint primaryEntry = loadVirtualTerrainPageTableEntry(pageTableBuffer, primarySlotIndex);
    const uint requiredFlags = virtualTerrainFlagAllocated | virtualTerrainFlagResident;
    if ((primaryEntry & requiredFlags) == requiredFlags) {
        const float inversePageMeters = computeVirtualTerrainLevelInversePageMeters(levelZeroTexelMeters, optimalLevel);
        const float2 localNormalized = materialCoordinatesMeters.xz * inversePageMeters - float2(primaryGlobalPage);
        const float2 atlasCoordinate = computeVirtualTerrainPhysicalAtlasCoordinate(
            primaryEntry & virtualTerrainPhysicalPageIndexMask, localNormalized, inverseAtlasExtentTexels);
        packedAlbedoRoughness = albedoRoughnessAtlasTexture.SampleLevel(atlasCoordinate, 0.0);
        packedNormalDetail = normalDetailAtlasTexture.SampleLevel(atlasCoordinate, 0.0);
        resolvedLevel = optimalLevel;
    } else {
        const int maximumFallbackLevel = min(optimalLevel + 2, int(virtualTerrainClipmapLevelCount) - 1);
        for (int candidateLevel = optimalLevel + 1; candidateLevel <= maximumFallbackLevel; ++candidateLevel) {
            if (trySampleVirtualTerrainAtlasLevel(stateBuffer, pageTableBuffer, albedoRoughnessAtlasTexture,
                                                  normalDetailAtlasTexture, levelZeroTexelMeters,
                                                  inverseAtlasExtentTexels, candidateLevel,
                                                  materialCoordinatesMeters.xz, packedAlbedoRoughness,
                                                  packedNormalDetail)) {
                resolvedLevel = candidateLevel;
                break;
            }
        }
    }
    if (resolvedLevel < 0) {
        return false;
    }

    if (resolvedLevel == optimalLevel && coarseCrossFadeWeight > 0.01 &&
        optimalLevel + 1 < int(virtualTerrainClipmapLevelCount)) {
        half4 coarseAlbedoRoughness = half4(0.0h, 0.0h, 0.0h, 0.0h);
        half4 coarseNormalDetail = half4(0.5h, 0.5h, 1.0h, 0.0h);
        if (trySampleVirtualTerrainAtlasLevel(stateBuffer, pageTableBuffer, albedoRoughnessAtlasTexture,
                                              normalDetailAtlasTexture, levelZeroTexelMeters, inverseAtlasExtentTexels,
                                              optimalLevel + 1, materialCoordinatesMeters.xz, coarseAlbedoRoughness,
                                              coarseNormalDetail)) {
            const half crossFadeHalf = half(saturate(coarseCrossFadeWeight));
            packedAlbedoRoughness = lerp(packedAlbedoRoughness, coarseAlbedoRoughness, crossFadeHalf);
            packedNormalDetail = lerp(packedNormalDetail, coarseNormalDetail, crossFadeHalf);
        }
    }

    shadingResultOut = finalizeVirtualTerrainMaterialFromPackedSamples(
        packedAlbedoRoughness, packedNormalDetail, cacheUniforms, sample, materialCoordinatesMeters, surfaceNormalUnit,
        radialUpUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters, isotropicFootprintMeters, surfaceGrid,
        true);

    const float slopeWeight =
        smoothstep(virtualTerrainMinimumUpwardCosine, virtualTerrainFullBlendUpwardCosine, upwardCosine);
    const float footprintWeight = smoothstep(
        virtualTerrainMinimumFootprintMeters, virtualTerrainFullBlendFootprintMeters, isotropicFootprintMeters);
    const float farRangeFade =
        1.0 - smoothstep(atlasMetricsAndActiveFlag.z, observerChartAndRange.w, eyeDistanceMeters);
    virtualTerrainBlendWeightOut = saturate(slopeWeight * footprintWeight * farRangeFade);
    return virtualTerrainBlendWeightOut > 1.0e-3;
}
