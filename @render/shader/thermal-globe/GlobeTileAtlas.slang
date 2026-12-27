// Equiangular cubed-sphere quadtree tile atlas lookup, seamless border sampling, and exact metric-tensor hillshading.
// References: Putman & Lin (2007); Horn (1981); Imhof (1982) (docs/credits.md).
#pragma once

#include "thermal-globe/GlobeTopographicContours.slang"
#include "thermal-globe/ThermalGlobeBuffers.slang"

struct GlobeCubeFaceProjection {
    uint cubeFaceIndex;
    float2 faceCoordinate;
    float3 axisU;
    float3 axisV;
    float tangentU;
    float tangentV;
};

struct GlobeTileAtlasSample {
    float3 linearMatteAlbedoRgb;
    float dryLandMask;
    float surfaceElevationMeters;
    float bedrockElevationMeters;
    float skinTemperatureKelvin;
    float liquidWaterMask;
    float3 rawSurfaceGradient;
    float3 rawBedrockGradient;
    float3 hillshadedNormal;
    float3 bedrockHillshadedNormal;
    float texelSpacingMeters;
};

// Matches GlobeCubeProjection.hpp face ordering identically (0:+X, 1:-X, 2:+Y, 3:-Y, 4:+Z, 5:-Z).
GlobeCubeFaceProjection projectDirectionToGlobeCubeFace(float3 unitDirection) {
    static const float twoOverPi = 0.63661977237;
    const float absoluteX = abs(unitDirection.x);
    const float absoluteY = abs(unitDirection.y);
    const float absoluteZ = abs(unitDirection.z);

    GlobeCubeFaceProjection projection;
    if (absoluteX >= absoluteY && absoluteX >= absoluteZ) {
        const float denominator = max(absoluteX, 1.0e-20);
        projection.cubeFaceIndex = unitDirection.x >= 0.0 ? 0u : 1u;
        projection.tangentU = unitDirection.y / denominator;
        projection.tangentV = unitDirection.z / denominator;
        projection.axisU = float3(0.0, 1.0, 0.0);
        projection.axisV = float3(0.0, 0.0, 1.0);
    } else if (absoluteY >= absoluteX && absoluteY >= absoluteZ) {
        const float denominator = max(absoluteY, 1.0e-20);
        projection.cubeFaceIndex = unitDirection.y >= 0.0 ? 2u : 3u;
        projection.tangentU = unitDirection.z / denominator;
        projection.tangentV = unitDirection.x / denominator;
        projection.axisU = float3(0.0, 0.0, 1.0);
        projection.axisV = float3(1.0, 0.0, 0.0);
    } else {
        const float denominator = max(absoluteZ, 1.0e-20);
        projection.cubeFaceIndex = unitDirection.z >= 0.0 ? 4u : 5u;
        projection.tangentU = unitDirection.x / denominator;
        projection.tangentV = unitDirection.y / denominator;
        projection.axisU = float3(1.0, 0.0, 0.0);
        projection.axisV = float3(0.0, 1.0, 0.0);
    }
    projection.faceCoordinate = saturate(float2(
        twoOverPi * atan(projection.tangentU) + 0.5,
        twoOverPi * atan(projection.tangentV) + 0.5
    ));
    return projection;
}

// Reconstructs exact world-space dimensionless surface slope via the Putman & Lin (2007) cubed-sphere inverse metric.
float3 reconstructCubedSphereGradient(
    float3 unitDirection, GlobeCubeFaceProjection projection, float derivativeAlphaOverRadius,
    float derivativeBetaOverRadius
) {
    const float tangentUSquared = projection.tangentU * projection.tangentU;
    const float tangentVSquared = projection.tangentV * projection.tangentV;
    const float secantSquaredU = 1.0 + tangentUSquared;
    const float secantSquaredV = 1.0 + tangentVSquared;
    const float deltaSquared = 1.0 + tangentUSquared + tangentVSquared;
    const float inverseDelta = rsqrt(deltaSquared);

    const float3 tangentBasisAlpha =
        (secantSquaredU * inverseDelta) * (projection.axisU - dot(unitDirection, projection.axisU) * unitDirection);
    const float3 tangentBasisBeta =
        (secantSquaredV * inverseDelta) * (projection.axisV - dot(unitDirection, projection.axisV) * unitDirection);

    const float inverseMetricAlphaAlpha = deltaSquared / secantSquaredU;
    const float inverseMetricBetaBeta = deltaSquared / secantSquaredV;
    const float inverseMetricAlphaBeta =
        (projection.tangentU * projection.tangentV * deltaSquared) / (secantSquaredU * secantSquaredV);

    const float componentAlpha =
        inverseMetricAlphaAlpha * derivativeAlphaOverRadius + inverseMetricAlphaBeta * derivativeBetaOverRadius;
    const float componentBeta =
        inverseMetricAlphaBeta * derivativeAlphaOverRadius + inverseMetricBetaBeta * derivativeBetaOverRadius;
    return componentAlpha * tangentBasisAlpha + componentBeta * tangentBasisBeta;
}

float3 computeSoftClampedHillshadedNormal(
    float3 unitDirection, float3 rawGradient, float reliefExaggeration, float slopeWeight
) {
    const float3 scaledGradient = rawGradient * (reliefExaggeration * slopeWeight);
    const float squaredMagnitude = dot(scaledGradient, scaledGradient);
    if (squaredMagnitude <= 1.0e-12) {
        return unitDirection;
    }
    const float softClampScale = rsqrt(1.0 + squaredMagnitude / (1.4 * 1.4));
    return normalize(unitDirection - scaledGradient * softClampScale);
}

GlobeTileAtlasSample sampleGlobeTileAtlas(
    float3 unitDirection, float3 rightDirectionStep, float3 downDirectionStep, bool evaluateBedrockGradient
) {
    static const float halfPi = 1.57079632679;
    static const float innerTexelsPerSide = 126.0;
    static const float totalTexelsPerSide = 128.0;
    static const float halfTexelStep = 0.5 / totalTexelsPerSide;
    static const uint maximumGridResolution = 4096u; // 1u << 12u

    const GlobeCubeFaceProjection projection = projectDirectionToGlobeCubeFace(unitDirection);
    // Seam-free LOD selection from continuous spherical footprint (never ddx(faceCoordinate)).
    const float pixelAngleRadians = max(max(length(rightDirectionStep), length(downDirectionStep)), 1.0e-7);
    const float requiredTilesPerSide = halfPi / (innerTexelsPerSide * pixelAngleRadians * 1.15);
    const uint targetLevelOfDetail = requiredTilesPerSide > 1.0
        ? min(uint(ceil(log2(requiredTilesPerSide))), 12u)
        : 0u;

    const uint quantizedU =
        min(uint(floor(projection.faceCoordinate.x * float(maximumGridResolution))), maximumGridResolution - 1u);
    const uint quantizedV =
        min(uint(floor(projection.faceCoordinate.y * float(maximumGridResolution))), maximumGridResolution - 1u);

    uint nodeIndex = projection.cubeFaceIndex;
    GlobeTileNodeRecord activeNode = loadGlobeTileQuadtreeNode(nodeIndex);
    for (uint depth = 0u; depth < targetLevelOfDetail; ++depth) {
        const uint bitShift = 11u - depth;
        const uint bitU = (quantizedU >> bitShift) & 1u;
        const uint bitV = (quantizedV >> bitShift) & 1u;
        const uint childNodeIndex = activeNode.childNodeIndices[bitU | (bitV << 1u)];
        if (childNodeIndex == 0xFFFFFFFFu) {
            break;
        }
        nodeIndex = childNodeIndex;
        activeNode = loadGlobeTileQuadtreeNode(nodeIndex);
    }

    const float sliceLayer = float(activeNode.sliceLevelBaseAndSpacing.x);
    const uint resolvedLevelOfDetail = min(activeNode.sliceLevelBaseAndSpacing.y, 12u);
    const float baseElevationMeters = asfloat(activeNode.sliceLevelBaseAndSpacing.z);
    const float texelSpacingMeters = max(asfloat(activeNode.sliceLevelBaseAndSpacing.w), 1.0e-3);

    const float tilesPerSide = exp2(float(resolvedLevelOfDetail));
    const float2 scaledFace = projection.faceCoordinate * tilesPerSide;
    const float2 tileOrigin = min(floor(scaledFace), float2(tilesPerSide - 1.0));
    const float2 localTileCoordinate = saturate(scaledFace - tileOrigin);
    // Seamless 1-texel border mapping: [0, 1] -> [1/128, 127/128]; +/-0.5/128 stays strictly within [0.5/128, 127.5/128].
    const float2 atlasCoordinate = (float2(1.0, 1.0) + localTileCoordinate * innerTexelsPerSide) / totalTexelsPerSide;

    const float4 encodedAlbedoAndLand = globeTileAlbedoAtlas.SampleLevel(float3(atlasCoordinate, sliceLayer), 0.0);
    const float4 centerElevationThermal =
        globeTileElevationThermalAtlas.SampleLevel(float3(atlasCoordinate, sliceLayer), 0.0);

    const float2 leftElevation = globeTileElevationThermalAtlas.SampleLevel(
        float3(atlasCoordinate - float2(halfTexelStep, 0.0), sliceLayer), 0.0).rg;
    const float2 rightElevation = globeTileElevationThermalAtlas.SampleLevel(
        float3(atlasCoordinate + float2(halfTexelStep, 0.0), sliceLayer), 0.0).rg;
    const float2 downElevation = globeTileElevationThermalAtlas.SampleLevel(
        float3(atlasCoordinate - float2(0.0, halfTexelStep), sliceLayer), 0.0).rg;
    const float2 upElevation = globeTileElevationThermalAtlas.SampleLevel(
        float3(atlasCoordinate + float2(0.0, halfTexelStep), sliceLayer), 0.0).rg;

    const float liquidWaterMask = saturate(centerElevationThermal.a);
    const float inverseTexelSpacing = 1.0 / texelSpacingMeters;
    const float3 rawSurfaceGradient = reconstructCubedSphereGradient(
        unitDirection, projection, (rightElevation.x - leftElevation.x) * inverseTexelSpacing,
        (upElevation.x - downElevation.x) * inverseTexelSpacing
    );
    const float3 rawBedrockGradient = (evaluateBedrockGradient || liquidWaterMask > 0.01)
        ? reconstructCubedSphereGradient(
              unitDirection, projection, (rightElevation.y - leftElevation.y) * inverseTexelSpacing,
              (upElevation.y - downElevation.y) * inverseTexelSpacing)
        : rawSurfaceGradient;

    // Continuous screen-footprint exaggeration prevents hillshade contrast jumps across LOD boundaries.
    const float continuousGroundSpacingMeters =
        pixelAngleRadians * max(uniforms.atmosphericShellParameters.z, 1.0) * 1.15;
    const float reliefExaggeration = 1.0 + clamp(continuousGroundSpacingMeters / 1500.0, 0.0, 12.0);
    const float waterMaskWeight = smoothstep(0.25, 0.55, liquidWaterMask);
    // Preserve crisp seabed shelf/ridge/trench relief in 2D map & flat inspection views while keeping sunlit 3D
    // orbital water shading physically subtle.
    const bool cartographicBathymetryRelief =
        uniforms.mapScaleAndVisibility.z > 0.5 || uniforms.mapScaleAndVisibility.w <= 0.5;
    const float bathymetrySlopeWeight = cartographicBathymetryRelief ? 0.38 : 0.16;
    const float naturalSlopeWeight = lerp(1.0, bathymetrySlopeWeight, waterMaskWeight);
    const float3 naturalGradient = lerp(rawSurfaceGradient, rawBedrockGradient, waterMaskWeight);

    GlobeTileAtlasSample sample;
    sample.linearMatteAlbedoRgb = encodedAlbedoAndLand.rgb * encodedAlbedoAndLand.rgb;
    sample.dryLandMask = saturate(encodedAlbedoAndLand.a);
    sample.surfaceElevationMeters = baseElevationMeters + centerElevationThermal.r;
    sample.bedrockElevationMeters = baseElevationMeters + centerElevationThermal.g;
    sample.skinTemperatureKelvin = max(centerElevationThermal.b, 0.0);
    sample.liquidWaterMask = liquidWaterMask;
    sample.rawSurfaceGradient = rawSurfaceGradient;
    sample.rawBedrockGradient = rawBedrockGradient;
    sample.hillshadedNormal =
        computeSoftClampedHillshadedNormal(unitDirection, naturalGradient, reliefExaggeration, naturalSlopeWeight);
    sample.bedrockHillshadedNormal = evaluateBedrockGradient
        ? computeSoftClampedHillshadedNormal(unitDirection, rawBedrockGradient, reliefExaggeration, 1.0)
        : sample.hillshadedNormal;
    sample.texelSpacingMeters = texelSpacingMeters;
    return sample;
}
