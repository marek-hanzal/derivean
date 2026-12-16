#pragma once

// Real J2000 deep-sky landmarks evaluated analytically in IAU galactic unit coordinates
// with fast dot-product bounding cones so off-target sky pixels pay virtually zero GPU cost:
// - Andromeda Galaxy (M31): l = 121.17 deg, b = -21.57 deg (3.1 x 1.0 deg tilted spiral + dust lane)
// - Large & Small Magellanic Clouds (LMC & SMC): (280.47, -32.89) and (302.81, -44.33)
// - Pleiades (M45): l = 166.57 deg, b = -23.52 deg (7 bright B-type stars + Merope reflection haze)
// - Orion Nebula (M42): l = 209.01 deg, b = -19.38 deg (luminous blue-rose H II core)

void buildDeepSkyTangentFrame(float3 objectCenterUnit, out float3 tangentEastUnit, out float3 tangentNorthUnit) {
    const float3 poleReference = abs(objectCenterUnit.z) < 0.95 ? float3(0.0, 0.0, 1.0) : float3(1.0, 0.0, 0.0);
    tangentEastUnit = normalize(cross(poleReference, objectCenterUnit));
    tangentNorthUnit = cross(objectCenterUnit, tangentEastUnit);
}

float hashDeepSkyPatch(float2 patchCoordinates) {
    float3 scrambled = frac(float3(patchCoordinates.xyx) * float3(0.1031, 0.1030, 0.0973));
    scrambled += dot(scrambled, scrambled.yzx + 33.33);
    return frac((scrambled.x + scrambled.y) * scrambled.z);
}

float evaluateDeepSkyCloudNoise2d(float2 coordinates) {
    const float2 cellOrigin = floor(coordinates);
    const float2 fraction = coordinates - cellOrigin;
    const float2 smoothStepFraction = fraction * fraction * (3.0 - 2.0 * fraction);
    const float bottom = lerp(hashDeepSkyPatch(cellOrigin), hashDeepSkyPatch(cellOrigin + float2(1.0, 0.0)), smoothStepFraction.x);
    const float top = lerp(hashDeepSkyPatch(cellOrigin + float2(0.0, 1.0)), hashDeepSkyPatch(cellOrigin + float2(1.0, 1.0)), smoothStepFraction.x);
    return lerp(bottom, top, smoothStepFraction.y);
}

float3 evaluateAndromedaGalaxy(float3 galacticDirection) {
    static const float3 andromedaCenterUnit = float3(-0.481381, 0.795660, -0.367691);
    const float alignment = dot(galacticDirection, andromedaCenterUnit);
    if (alignment < 0.9960) {
        return float3(0.0);
    }
    float3 tangentEast;
    float3 tangentNorth;
    buildDeepSkyTangentFrame(andromedaCenterUnit, tangentEast, tangentNorth);
    const float3 offset = galacticDirection - andromedaCenterUnit * alignment;
    const float localEast = dot(offset, tangentEast);
    const float localNorth = dot(offset, tangentNorth);
    // Position angle tilted ~38 degrees across galactic longitude/latitude.
    static const float cosineTilt = 0.78801;
    static const float sineTilt = 0.61566;
    const float majorAxisRadians = localEast * cosineTilt + localNorth * sineTilt;
    const float minorAxisRadians = -localEast * sineTilt + localNorth * cosineTilt;

    // 3.1 deg x 1.0 deg apparent semi-axes (0.027 rad x 0.0087 rad).
    const float2 normalizedDisc = float2(majorAxisRadians / 0.0275, minorAxisRadians / 0.0088);
    const float discRadius = length(normalizedDisc);
    const float bulgeRadius = length(float2(majorAxisRadians / 0.0048, minorAxisRadians / 0.0036));
    const float bulgeGlow = 0.095 * exp(-pow(bulgeRadius, 0.85));
    const float spiralAngle = atan2(normalizedDisc.y, normalizedDisc.x);
    const float spiralContrast = 0.82 + 0.28 * cos(2.0 * spiralAngle - 5.2 * log(max(discRadius, 0.12)));
    const float discGlow = 0.036 * exp(-discRadius * 1.85) * spiralContrast;
    // Subtle dark foreground dust lane on the northwest edge of M31's disc.
    const float dustLaneProfile =
        exp(-pow((minorAxisRadians + 0.0022) / 0.0014, 2.0)) * exp(-pow(majorAxisRadians / 0.019, 2.0));
    const float dustTransmission = 1.0 - 0.58 * dustLaneProfile;

    const float3 bulgeColor = float3(1.05, 0.97, 0.86);
    const float3 discColor = float3(0.76, 0.86, 1.04);
    return (bulgeColor * bulgeGlow + discColor * discGlow) * dustTransmission;
}

float3 evaluateMagellanicClouds(float3 galacticDirection) {
    float3 radiance = float3(0.0);

    // Large Magellanic Cloud (l = 280.47 deg, b = -32.89 deg).
    static const float3 largeCloudCenterUnit = float3(0.152527, -0.825761, -0.543004);
    const float largeAlignment = dot(galacticDirection, largeCloudCenterUnit);
    if (largeAlignment > 0.9850) {
        float3 tangentEast;
        float3 tangentNorth;
        buildDeepSkyTangentFrame(largeCloudCenterUnit, tangentEast, tangentNorth);
        const float3 offset = galacticDirection - largeCloudCenterUnit * largeAlignment;
        const float2 localCoordinates = float2(dot(offset, tangentEast), dot(offset, tangentNorth));
        const float2 rotatedBar = float2(
            localCoordinates.x * 0.86 + localCoordinates.y * 0.51,
            -localCoordinates.x * 0.51 + localCoordinates.y * 0.86);
        const float cloudRadius = length(localCoordinates / float2(0.052, 0.044));
        const float barRadius = length(rotatedBar / float2(0.032, 0.011));
        const float patchTexture =
            0.65 + 0.55 * evaluateDeepSkyCloudNoise2d(localCoordinates * 65.0 + float2(4.2, 1.9)) +
            0.25 * evaluateDeepSkyCloudNoise2d(localCoordinates * 145.0 + float2(9.1, 3.7));
        const float envelope = (0.022 * exp(-cloudRadius * 1.9) + 0.024 * exp(-barRadius * 2.1)) * patchTexture;
        // 30 Doradus (Tarantula Nebula) compact luminous cyan-rose starburst knot.
        const float tarantulaDistance = length(localCoordinates - float2(0.016, 0.008));
        const float tarantulaGlow = 0.045 * exp(-pow(tarantulaDistance / 0.0042, 1.6));
        radiance += float3(0.78, 0.88, 1.04) * envelope + float3(0.95, 0.72, 0.86) * tarantulaGlow;
    }

    // Small Magellanic Cloud (l = 302.81 deg, b = -44.33 deg).
    static const float3 smallCloudCenterUnit = float3(0.387602, -0.601247, -0.698761);
    const float smallAlignment = dot(galacticDirection, smallCloudCenterUnit);
    if (smallAlignment > 0.9940) {
        float3 tangentEast;
        float3 tangentNorth;
        buildDeepSkyTangentFrame(smallCloudCenterUnit, tangentEast, tangentNorth);
        const float3 offset = galacticDirection - smallCloudCenterUnit * smallAlignment;
        const float2 localCoordinates = float2(dot(offset, tangentEast), dot(offset, tangentNorth));
        const float2 rotatedCloud = float2(
            localCoordinates.x * 0.78 - localCoordinates.y * 0.62,
            localCoordinates.x * 0.62 + localCoordinates.y * 0.78);
        const float dwarfRadius = length(rotatedCloud / float2(0.026, 0.015));
        const float patchTexture = 0.72 + 0.50 * evaluateDeepSkyCloudNoise2d(localCoordinates * 95.0 + float2(2.7, 8.3));
        radiance += float3(0.76, 0.86, 1.03) * (0.026 * exp(-dwarfRadius * 2.0) * patchTexture);
    }

    return radiance;
}

float3 evaluatePleiadesCluster(float3 galacticDirection, float pixelAngleRadians) {
    static const float3 pleiadesCenterUnit = float3(-0.891842, 0.212949, -0.399088);
    const float alignment = dot(galacticDirection, pleiadesCenterUnit);
    if (alignment < 0.9985) {
        return float3(0.0);
    }
    static const float3 pleiadesEastUnit = float3(-0.232246, -0.972657, 0.000000);
    static const float3 pleiadesNorthUnit = float3(-0.388176, 0.092687, 0.916913);
    const float3 offset = galacticDirection - pleiadesCenterUnit * alignment;
    const float2 localCoordinates = float2(dot(offset, pleiadesEastUnit), dot(offset, pleiadesNorthUnit));

    // Exact J2000 relative offsets [rad] and relative V-band flux weights for the 7 brightest Pleiades stars:
    // Alcyone, Atlas, Electra, Maia, Merope, Taygeta, Pleione.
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
    const float fluxConservation = min(1.0, (0.00055 * 0.00055) / (baseSigmaRadians * baseSigmaRadians));
    float starContribution = 0.0;
    float nebulaContribution = 0.0;
    for (uint sisterIndex = 0u; sisterIndex < 7u; ++sisterIndex) {
        const float2 starDelta = localCoordinates - sevenSisters[sisterIndex].xy;
        const float squaredDistance = dot(starDelta, starDelta);
        const float fluxWeight = sevenSisters[sisterIndex].z;
        starContribution += fluxWeight * exp(-squaredDistance / (2.0 * baseSigmaRadians * baseSigmaRadians));
        nebulaContribution += fluxWeight * exp(-squaredDistance / (2.0 * 0.0038 * 0.0038));
    }
    const float clusterEnvelope = exp(-dot(localCoordinates, localCoordinates) / (2.0 * 0.0105 * 0.0105));
    const float3 hotBlueStarColor = float3(0.76, 0.89, 1.08);
    const float3 reflectionNebulaColor = float3(0.42, 0.68, 1.08);
    return hotBlueStarColor * (starContribution * 1.45 * fluxConservation) +
           reflectionNebulaColor * (0.015 * nebulaContribution + 0.008 * clusterEnvelope);
}

float3 evaluateOrionNebula(float3 galacticDirection, float pixelAngleRadians) {
    static const float3 orionCenterUnit = float3(-0.824945, -0.457532, -0.331858);
    const float alignment = dot(galacticDirection, orionCenterUnit);
    if (alignment < 0.9985) {
        return float3(0.0);
    }
    float3 tangentEast;
    float3 tangentNorth;
    buildDeepSkyTangentFrame(orionCenterUnit, tangentEast, tangentNorth);
    const float3 offset = galacticDirection - orionCenterUnit * alignment;
    const float2 localCoordinates = float2(dot(offset, tangentEast), dot(offset, tangentNorth));
    const float distanceRadians = length(localCoordinates);
    const float wispModulation = 0.74 + 0.42 * evaluateDeepSkyCloudNoise2d(localCoordinates * 240.0 + float2(5.1, 2.3));
    const float coreSigma = max(0.00070, 0.65 * pixelAngleRadians);
    const float trapeziumCore = 0.65 * exp(-distanceRadians * distanceRadians / (2.0 * coreSigma * coreSigma));
    const float innerNebula = 0.095 * exp(-distanceRadians / 0.0024) * wispModulation;
    const float outerRoseHalo = 0.032 * exp(-distanceRadians / 0.0068) * wispModulation;
    return float3(0.86, 0.94, 1.06) * trapeziumCore +
           float3(0.68, 0.86, 1.02) * innerNebula +
           float3(0.96, 0.56, 0.74) * outerRoseHalo;
}

float3 evaluateDeepSkyObjects(float3 galacticDirection, float pixelAngleRadians) {
    const float lengthSquared = dot(galacticDirection, galacticDirection);
    if (lengthSquared < 1.0e-6) {
        return float3(0.0);
    }
    const float3 unitGalacticDirection = galacticDirection * rsqrt(lengthSquared);
    return evaluateAndromedaGalaxy(unitGalacticDirection) +
           evaluateMagellanicClouds(unitGalacticDirection) +
           evaluatePleiadesCluster(unitGalacticDirection, pixelAngleRadians) +
           evaluateOrionNebula(unitGalacticDirection, pixelAngleRadians);
}
