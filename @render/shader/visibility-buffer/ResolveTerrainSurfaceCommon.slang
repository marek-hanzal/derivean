// Shared analytical attribute interpolation, analytical ray-differential footprint & Weingarten curvature
// reduction, and 48-byte ResolvedSurfaceSample packing for CDLOD (channel 1) and Volumetric (channel 2) terrain.
#pragma once

#include "planet-surface/SurfaceWeatheringFields.slang"
#include "planet-surface/VolumetricTerrainCommon.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

struct DecodedTerrainResolveVertex {
    float3 eyeRelativePositionMeters;
    float3 worldCurvedNormal;
    float3 materialCoordinatesMeters;
    float4 linearAlbedoAndBakedOcclusion;
    float4 primarySurfaceWeights;
    float4 cryosphereAndSandWeights;
    float4 bedrockLithologyWeights;
    float4 opticalStrataAndTemperature;
    float4 moltenCrustParameters;
};

DecodedTerrainResolveVertex buildDecodedTerrainResolveVertex(
    PlanetSurfaceUniforms uniforms, float2 chartMeters, float elevationMeters, float3 unitNormalChart,
    uint materialBits, float packedTemperatureWord, float packedAlbedoWord, float stratigraphicHeightOffsetMeters,
    float fractureProximity
) {
    const VolumetricTerrainVertexOutput packed = buildVolumetricTerrainVertexOutput(
        uniforms, chartMeters, elevationMeters, unitNormalChart, materialBits, packedTemperatureWord, packedAlbedoWord,
        stratigraphicHeightOffsetMeters, fractureProximity);

    DecodedTerrainResolveVertex vertex;
    vertex.eyeRelativePositionMeters = packed.surfaceOffsetFromEyeMeters;
    vertex.worldCurvedNormal = packed.worldCurvedNormal;
    vertex.materialCoordinatesMeters = packed.materialCoordinatesMeters;
    vertex.linearAlbedoAndBakedOcclusion = packed.linearAlbedoAndBakedOcclusion;
    vertex.primarySurfaceWeights = packed.primarySurfaceWeights;
    vertex.cryosphereAndSandWeights = packed.cryosphereAndSandWeights;
    vertex.bedrockLithologyWeights = packed.bedrockLithologyWeights;
    vertex.opticalStrataAndTemperature = packed.opticalStrataAndTemperature;
    vertex.moltenCrustParameters = packed.moltenCrustParameters;
    return vertex;
}

ResolvedSurfaceSample resolveTerrainTriangleSample(
    uint channelIdentifier, DecodedTerrainResolveVertex vertexZero, DecodedTerrainResolveVertex vertexOne,
    DecodedTerrainResolveVertex vertexTwo, VisibilityPixelRayFrame rayFrame, float linearViewDepthMeters,
    PlanetSurfaceUniforms uniforms
) {
    const AnalyticalTriangleDifferentials differentials = evaluateAnalyticalTriangleBarycentrics(
        vertexZero.eyeRelativePositionMeters, vertexOne.eyeRelativePositionMeters, vertexTwo.eyeRelativePositionMeters,
        rayFrame, linearViewDepthMeters);
    const float3 weights = differentials.barycentricWeights;
    const float3 derivativeX = differentials.barycentricDerivativeX;
    const float3 derivativeY = differentials.barycentricDerivativeY;

    const float3 rawWorldNormal =
        vertexZero.worldCurvedNormal * weights.x + vertexOne.worldCurvedNormal * weights.y +
        vertexTwo.worldCurvedNormal * weights.z;
    const float3 surfaceNormalUnit = normalize(rawWorldNormal);
    const float3 surfaceOffsetFromEyeMeters = differentials.hitPositionEyeRelativeMeters;
    const float eyeDistanceMeters = max(length(surfaceOffsetFromEyeMeters), 1.0e-5);
    const float3 viewDirectionUnit = -surfaceOffsetFromEyeMeters / eyeDistanceMeters;
    const float3 surfacePointMeters = surfaceOffsetFromEyeMeters + uniforms.localObserverAndSolarRadiusRadians.xyz;
    const float3 radialUpUnit = normalize(surfacePointMeters);

    const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 southTangentUnit = cross(eastTangentUnit, radialUpUnit);
    const float3 surfaceNormalChartUnit = float3(
        dot(surfaceNormalUnit, eastTangentUnit), dot(surfaceNormalUnit, radialUpUnit),
        dot(surfaceNormalUnit, southTangentUnit));

    const float3 materialDerivativeX =
        vertexZero.materialCoordinatesMeters * derivativeX.x + vertexOne.materialCoordinatesMeters * derivativeX.y +
        vertexTwo.materialCoordinatesMeters * derivativeX.z;
    const float3 materialDerivativeY =
        vertexZero.materialCoordinatesMeters * derivativeY.x + vertexOne.materialCoordinatesMeters * derivativeY.y +
        vertexTwo.materialCoordinatesMeters * derivativeY.z;
    const float3 worldNormalDerivativeX =
        vertexZero.worldCurvedNormal * derivativeX.x + vertexOne.worldCurvedNormal * derivativeX.y +
        vertexTwo.worldCurvedNormal * derivativeX.z;
    const float3 worldNormalDerivativeY =
        vertexZero.worldCurvedNormal * derivativeY.x + vertexOne.worldCurvedNormal * derivativeY.y +
        vertexTwo.worldCurvedNormal * derivativeY.z;
    const float stratigraphicOffsetDerivativeX =
        vertexZero.moltenCrustParameters.z * derivativeX.x + vertexOne.moltenCrustParameters.z * derivativeX.y +
        vertexTwo.moltenCrustParameters.z * derivativeX.z;
    const float stratigraphicOffsetDerivativeY =
        vertexZero.moltenCrustParameters.z * derivativeY.x + vertexOne.moltenCrustParameters.z * derivativeY.y +
        vertexTwo.moltenCrustParameters.z * derivativeY.z;

    const float horizontalFootprintMeters =
        max(max(length(materialDerivativeX.xz), length(materialDerivativeY.xz)), 1.0e-3);
    const float verticalFootprintMeters = max(max(abs(materialDerivativeX.y), abs(materialDerivativeY.y)), 1.0e-3);
    const float isotropicFootprintMeters = max(max(length(materialDerivativeX), length(materialDerivativeY)), 1.0e-3);

    const float analyticalScaledCurvature = evaluateScreenSpaceSurfaceCurvature(
        differentials.positionDerivativeX, differentials.positionDerivativeY, worldNormalDerivativeX,
        worldNormalDerivativeY, surfaceNormalUnit, viewDirectionUnit, eyeDistanceMeters);

    const float4 linearAlbedoAndOcclusion =
        vertexZero.linearAlbedoAndBakedOcclusion * weights.x + vertexOne.linearAlbedoAndBakedOcclusion * weights.y +
        vertexTwo.linearAlbedoAndBakedOcclusion * weights.z;
    const float4 primarySurfaceWeights =
        vertexZero.primarySurfaceWeights * weights.x + vertexOne.primarySurfaceWeights * weights.y +
        vertexTwo.primarySurfaceWeights * weights.z;
    const float4 cryosphereAndSandWeights =
        vertexZero.cryosphereAndSandWeights * weights.x + vertexOne.cryosphereAndSandWeights * weights.y +
        vertexTwo.cryosphereAndSandWeights * weights.z;
    const float4 bedrockLithologyWeights =
        vertexZero.bedrockLithologyWeights * weights.x + vertexOne.bedrockLithologyWeights * weights.y +
        vertexTwo.bedrockLithologyWeights * weights.z;
    const float4 opticalStrataAndTemperature =
        vertexZero.opticalStrataAndTemperature * weights.x + vertexOne.opticalStrataAndTemperature * weights.y +
        vertexTwo.opticalStrataAndTemperature * weights.z;
    const float4 moltenCrustParameters =
        vertexZero.moltenCrustParameters * weights.x + vertexOne.moltenCrustParameters * weights.y +
        vertexTwo.moltenCrustParameters * weights.z;

    const float stratigraphicHeightOffsetMeters = moltenCrustParameters.z;
    const bool hasCustomStratigraphicCoordinate =
        abs(stratigraphicHeightOffsetMeters) > 1.0e-4 || abs(stratigraphicOffsetDerivativeX) > 1.0e-4 ||
        abs(stratigraphicOffsetDerivativeY) > 1.0e-4;
    float stratigraphicFootprintMeters = verticalFootprintMeters;
    float3 stratigraphicGradientDirectionChart = float3(0.0, 1.0, 0.0);
    float stratigraphicDipExposure = 0.0;
    if (hasCustomStratigraphicCoordinate) {
        const float stratigraphicDerivativeX = materialDerivativeX.y + stratigraphicOffsetDerivativeX;
        const float stratigraphicDerivativeY = materialDerivativeY.y + stratigraphicOffsetDerivativeY;
        stratigraphicFootprintMeters =
            max(max(abs(stratigraphicDerivativeX), abs(stratigraphicDerivativeY)), 1.0e-3);
        const float3 crossY = cross(surfaceNormalChartUnit, materialDerivativeY);
        const float3 crossX = cross(materialDerivativeX, surfaceNormalChartUnit);
        const float determinant = dot(materialDerivativeX, crossY);
        if (abs(determinant) > 1.0e-6) {
            const float3 rawTangentGradient =
                (stratigraphicDerivativeX * crossY + stratigraphicDerivativeY * crossX) / determinant;
            const float gradientMagnitude = length(rawTangentGradient);
            const float clampedMagnitude = min(gradientMagnitude, 1.25);
            if (gradientMagnitude > 1.0e-5) {
                stratigraphicGradientDirectionChart = rawTangentGradient * (clampedMagnitude / gradientMagnitude);
                stratigraphicDipExposure = saturate(clampedMagnitude);
            }
        }
    }

    const uint packedTemperature =
        (f32tof16(clamp(opticalStrataAndTemperature.w, 0.0, 65000.0)) & 0xFFFFu) |
        ((uint(round(saturate(moltenCrustParameters.x) * 255.0)) & 0xFFu) << 16u) |
        ((uint(round(saturate(moltenCrustParameters.w) * 255.0)) & 0xFFu) << 24u);

    const uint packedWeightsTailAndChannel =
        (uint(round(saturate(primarySurfaceWeights.w) * 255.0)) & 0xFFu) |
        ((uint(round(saturate(cryosphereAndSandWeights.x) * 255.0)) & 0xFFu) << 8u) |
        ((uint(round(saturate(cryosphereAndSandWeights.y) * 255.0)) & 0xFFu) << 16u) |
        ((channelIdentifier & 0xFFu) << 24u);

    ResolvedSurfaceSample sample;
    sample.word0 = uint4(
        packOctahedralUnitNormalSnorm16(surfaceNormalUnit),
        packHalf2Words(max(linearAlbedoAndOcclusion.xy, float2(0.0, 0.0))),
        packHalf2Words(float2(max(linearAlbedoAndOcclusion.z, 0.0), saturate(linearAlbedoAndOcclusion.w))),
        packUnorm8x4Words(float4(opticalStrataAndTemperature.x, opticalStrataAndTemperature.y,
                                 opticalStrataAndTemperature.z, moltenCrustParameters.y)));
    sample.word1 = uint4(
        packHalf2Words(float2(horizontalFootprintMeters, verticalFootprintMeters)),
        packHalf2Words(float2(isotropicFootprintMeters, analyticalScaledCurvature)),
        packedTemperature,
        packHalf2Words(float2(stratigraphicHeightOffsetMeters, stratigraphicFootprintMeters)));
    sample.word2 = uint4(
        packUnorm8x4Words(bedrockLithologyWeights),
        packUnorm8x4Words(float4(cryosphereAndSandWeights.w, primarySurfaceWeights.y, primarySurfaceWeights.z,
                                 cryosphereAndSandWeights.z)),
        packedWeightsTailAndChannel,
        packSignedVectorAndUnorm8(stratigraphicGradientDirectionChart, 1.25, stratigraphicDipExposure));
    return sample;
}
