#pragma once

// Ultra-lean analytical crisp sub-pixel deep-sky clusters & core stars evaluated per-pixel
// (zero 2D cloud noise, zero atan2/log/pow; all extended diffuse galaxies & nebulae are baked
// into the 2048x1024 RGBA16F Milky Way sky texture at startup via DeepSkyNebulaeAndClusters.slang).
// Covers: Pleiades (M45) 7 Sisters, Orion Trapezium core (M42), Omega Centauri (NGC 5139),
// 47 Tucanae (NGC 104), Double Cluster in Perseus (NGC 869 & NGC 884), and Eta Carinae core.

float3 evaluatePleiadesCluster(float3 unitGalacticDirection, float pixelAngleRadians) {
    static const float3 pleiadesCenterUnit = float3(-0.891842, 0.212949, -0.399088);
    const float alignment = dot(unitGalacticDirection, pleiadesCenterUnit);
    if (alignment < 0.9985) {
        return float3(0.0);
    }
    static const float3 pleiadesEastUnit = float3(-0.232246, -0.972657, 0.000000);
    static const float3 pleiadesNorthUnit = float3(-0.388176, 0.092687, 0.916913);
    const float3 offset = unitGalacticDirection - pleiadesCenterUnit * alignment;
    const float2 localCoordinates = float2(dot(offset, pleiadesEastUnit), dot(offset, pleiadesNorthUnit));

    static const float3 sevenSisters[7] = {
        float3( 0.001563,  0.001151, 1.000),
        float3( 0.007105,  0.004993, 0.497),
        float3(-0.006230, -0.005724, 0.461),
        float3(-0.006401,  0.000107, 0.398),
        float3(-0.000012, -0.003980, 0.299),
        float3(-0.009389, -0.000254, 0.268),
        float3( 0.006195,  0.006131, 0.128),
    };
    const float baseSigmaRadians = max(0.00048, 0.55 * pixelAngleRadians);
    const float inverseTwoSigmaSquared = 0.5 / (baseSigmaRadians * baseSigmaRadians);
    const float fluxConservation = min(1.0, (0.00055 * 0.00055) / (baseSigmaRadians * baseSigmaRadians));
    float starContribution = 0.0;
    float nebulaContribution = 0.0;
    for (uint sisterIndex = 0u; sisterIndex < 7u; ++sisterIndex) {
        const float2 starDelta = localCoordinates - sevenSisters[sisterIndex].xy;
        const float squaredDistance = dot(starDelta, starDelta);
        const float fluxWeight = sevenSisters[sisterIndex].z;
        starContribution += fluxWeight * exp(-squaredDistance * inverseTwoSigmaSquared);
        nebulaContribution += fluxWeight * exp(-squaredDistance * 34626.0);
    }
    const float clusterEnvelope = exp(-dot(localCoordinates, localCoordinates) * 4535.0);
    return float3(0.76, 0.89, 1.08) * (starContribution * 1.45 * fluxConservation) +
           float3(0.42, 0.68, 1.08) * (0.015 * nebulaContribution + 0.008 * clusterEnvelope);
}

float3 evaluatePerseusDoubleCluster(float3 unitGalacticDirection, float pixelAngleRadians) {
    static const float3 doubleClusterMidpoint = float3(-0.703705, 0.707645, -0.063924);
    const float alignment = dot(unitGalacticDirection, doubleClusterMidpoint);
    if (alignment < 0.9997) {
        return float3(0.0);
    }
    static const float3 clusterEast = float3(-0.709100, -0.705107, 0.000000);
    static const float3 clusterNorth = float3(-0.045074, 0.045330, 0.997955);
    const float3 offset = unitGalacticDirection - doubleClusterMidpoint * alignment;
    const float2 localCoordinates = float2(dot(offset, clusterEast), dot(offset, clusterNorth));
    static const float2 ngc869Offset = float2(-0.003670, -0.001308);
    static const float2 ngc884Offset = float2( 0.003670,  0.001308);

    static const float4 clusterJewels[12] = {
        float4(-0.0007,  0.0004, 1.00, 0.0), float4( 0.0009, -0.0008, 0.82, 0.0),
        float4(-0.0018, -0.0011, 0.68, 0.0), float4( 0.0016,  0.0013, 0.62, 0.0),
        float4(-0.0003,  0.0021, 0.55, 1.0), float4( 0.0024, -0.0002, 0.48, 0.0),
        float4( 0.0006,  0.0005, 0.95, 0.0), float4(-0.0011, -0.0006, 0.76, 0.0),
        float4( 0.0019, -0.0012, 0.64, 1.0), float4(-0.0017,  0.0014, 0.58, 0.0),
        float4( 0.0002, -0.0020, 0.52, 0.0), float4(-0.0023,  0.0001, 0.46, 0.0),
    };
    const float starSigma = max(0.00044, 0.58 * pixelAngleRadians);
    const float inverseTwoSigmaSquared = 0.5 / (starSigma * starSigma);
    const float fluxScale = min(1.0, (0.00055 * 0.00055) / (starSigma * starSigma));
    float3 radiance = float3(0.0);
    for (uint jewelIndex = 0u; jewelIndex < 12u; ++jewelIndex) {
        const float2 clusterCenter = jewelIndex < 6u ? ngc869Offset : ngc884Offset;
        const float2 starDelta = localCoordinates - (clusterCenter + clusterJewels[jewelIndex].xy);
        const float gaussian = exp(-dot(starDelta, starDelta) * inverseTwoSigmaSquared);
        const float3 jewelColor =
            clusterJewels[jewelIndex].w > 0.5 ? float3(1.18, 0.76, 0.44) : float3(0.78, 0.91, 1.12);
        radiance += jewelColor * (gaussian * clusterJewels[jewelIndex].z * 1.15 * fluxScale);
    }
    const float sheen869 = exp(-dot(localCoordinates - ngc869Offset, localCoordinates - ngc869Offset) * 86805.0);
    const float sheen884 = exp(-dot(localCoordinates - ngc884Offset, localCoordinates - ngc884Offset) * 94518.0);
    return radiance + float3(0.68, 0.84, 1.06) * (0.040 * (sheen869 + sheen884));
}

float3 evaluateCompactGlobularAndCore(
    float3 unitGalacticDirection,
    float3 centerUnit,
    float boundingCosine,
    float coreRadiusRadians,
    float haloRadiusRadians,
    float peakRadiance,
    float3 tintColor
) {
    const float alignment = dot(unitGalacticDirection, centerUnit);
    if (alignment < boundingCosine) {
        return float3(0.0);
    }
    const float squaredDistance = max(0.0, 2.0 * (1.0 - alignment));
    const float angularRadius = sqrt(squaredDistance);
    const float coreRatioSquared = squaredDistance / (coreRadiusRadians * coreRadiusRadians);
    const float kingBase = 1.0 + coreRatioSquared;
    const float kingCore = peakRadiance * rsqrt(kingBase) / kingBase;
    const float softHalo = (0.28 * peakRadiance) * exp(-angularRadius / haloRadiusRadians);
    return tintColor * (kingCore + softHalo);
}

float3 evaluateDeepSkyObjects(float3 unitGalacticDirection, float pixelAngleRadians) {
    float3 radiance = evaluatePleiadesCluster(unitGalacticDirection, pixelAngleRadians);
    radiance += evaluatePerseusDoubleCluster(unitGalacticDirection, pixelAngleRadians);

    // Omega Centauri (NGC 5139) and 47 Tucanae (NGC 104) golden globular cluster cores.
    radiance += evaluateCompactGlobularAndCore(
        unitGalacticDirection, float3(0.609271, -0.749708, 0.258313), 0.99982,
        0.0021, 0.0055, 0.24, float3(1.04, 0.95, 0.80));
    radiance += evaluateCompactGlobularAndCore(
        unitGalacticDirection, float3(0.415323, -0.573957, -0.705748), 0.99987,
        0.0015, 0.0040, 0.22, float3(1.04, 0.95, 0.80));
    return radiance;
}
