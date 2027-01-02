#pragma once

// Extended diffuse J2000 deep-sky objects baked ONCE into the 2048x1024 RGBA16F Milky Way
// sky texture by BakeComputedMilkyWay.comp.slang (zero per-frame ALU and zero fragment register cost!):
// - Andromeda Galaxy (M31), Large & Small Magellanic Clouds (LMC & SMC), Orion Nebula diffuse halo (M42),
// - Triangulum Galaxy (M33), Carina Nebula (NGC 3372), Lagoon Nebula (M8).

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

float3 evaluateBakedAndromedaAndTriangulum(float3 galacticDirection) {
    float3 radiance = float3(0.0);

    // Andromeda Galaxy (M31): l = 121.17 deg, b = -21.57 deg.
    static const float3 andromedaCenterUnit = float3(-0.481381, 0.795660, -0.367691);
    const float andromedaAlignment = dot(galacticDirection, andromedaCenterUnit);
    if (andromedaAlignment > 0.9960) {
        float3 tangentEast;
        float3 tangentNorth;
        buildDeepSkyTangentFrame(andromedaCenterUnit, tangentEast, tangentNorth);
        const float3 offset = galacticDirection - andromedaCenterUnit * andromedaAlignment;
        const float localEast = dot(offset, tangentEast);
        const float localNorth = dot(offset, tangentNorth);
        const float majorAxisRadians = localEast * 0.78801 + localNorth * 0.61566;
        const float minorAxisRadians = -localEast * 0.61566 + localNorth * 0.78801;
        const float2 normalizedDisc = float2(majorAxisRadians / 0.0275, minorAxisRadians / 0.0088);
        const float discRadius = length(normalizedDisc);
        const float bulgeRadius = length(float2(majorAxisRadians / 0.0048, minorAxisRadians / 0.0036));
        const float bulgeGlow = 0.095 * exp(-(bulgeRadius > 1.0e-6 ? pow(bulgeRadius, 0.85) : 0.0));
        const float spiralAngle = atan2(normalizedDisc.y, normalizedDisc.x);
        const float spiralContrast = 0.82 + 0.28 * cos(2.0 * spiralAngle - 5.2 * log(max(discRadius, 0.12)));
        const float discGlow = 0.036 * exp(-discRadius * 1.85) * spiralContrast;
        const float dustLaneMinorScaled = (minorAxisRadians + 0.0022) / 0.0014;
        const float dustLaneMajorScaled = majorAxisRadians / 0.019;
        const float dustLaneProfile =
            exp(-(dustLaneMinorScaled * dustLaneMinorScaled)) * exp(-(dustLaneMajorScaled * dustLaneMajorScaled));
        radiance += (float3(1.05, 0.97, 0.86) * bulgeGlow + float3(0.76, 0.86, 1.04) * discGlow) *
                    (1.0 - 0.58 * dustLaneProfile);
    }

    // Triangulum Galaxy (M33): l = 133.61 deg, b = -31.33 deg.
    static const float3 triangulumCenterUnit = float3(-0.589172, 0.618475, -0.519966);
    const float triangulumAlignment = dot(galacticDirection, triangulumCenterUnit);
    if (triangulumAlignment > 0.9994) {
        float3 tangentEast;
        float3 tangentNorth;
        buildDeepSkyTangentFrame(triangulumCenterUnit, tangentEast, tangentNorth);
        const float3 offset = galacticDirection - triangulumCenterUnit * triangulumAlignment;
        const float localEast = dot(offset, tangentEast);
        const float localNorth = dot(offset, tangentNorth);
        const float majorAxis = localEast * 0.92 + localNorth * 0.39;
        const float minorAxis = -localEast * 0.39 + localNorth * 0.92;
        const float2 discCoordinates = float2(majorAxis / 0.0110, minorAxis / 0.0072);
        const float discRadius = length(discCoordinates);
        const float spiralAngle = atan2(discCoordinates.y, discCoordinates.x);
        const float spiralArms = 0.72 + 0.38 * cos(2.0 * spiralAngle - 4.4 * log(max(discRadius, 0.14)));
        const float patchTexture = 0.78 + 0.36 * evaluateDeepSkyCloudNoise2d(discCoordinates * 4.5 + float2(3.1, 7.4));
        const float scaledDiscRadius = discRadius / 0.32;
        const float coreGlow = 0.056 * exp(-(scaledDiscRadius > 1.0e-6 ? pow(scaledDiscRadius, 1.15) : 0.0));
        const float armGlow = 0.032 * exp(-discRadius * 1.90) * spiralArms * patchTexture;
        radiance += float3(1.02, 0.96, 0.88) * coreGlow + float3(0.70, 0.86, 1.08) * armGlow;
    }

    return radiance;
}

float3 evaluateBakedMagellanicClouds(float3 galacticDirection) {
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
        const float tarantulaDistance = length(localCoordinates - float2(0.016, 0.008));
        const float scaledTarantulaDistance = tarantulaDistance / 0.0042;
        const float tarantulaGlow =
            0.045 * exp(-(scaledTarantulaDistance > 1.0e-6 ? pow(scaledTarantulaDistance, 1.6) : 0.0));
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

float3 evaluateBakedEmissionNebulae(float3 galacticDirection) {
    float3 radiance = float3(0.0);

    // Orion Nebula (M42) diffuse ionized cloud: l = 209.01 deg, b = -19.38 deg.
    static const float3 orionCenterUnit = float3(-0.824945, -0.457532, -0.331858);
    const float orionAlignment = dot(galacticDirection, orionCenterUnit);
    if (orionAlignment > 0.9985) {
        float3 tangentEast;
        float3 tangentNorth;
        buildDeepSkyTangentFrame(orionCenterUnit, tangentEast, tangentNorth);
        const float3 offset = galacticDirection - orionCenterUnit * orionAlignment;
        const float2 localCoordinates = float2(dot(offset, tangentEast), dot(offset, tangentNorth));
        const float distanceRadians = length(localCoordinates);
        const float wispModulation = 0.74 + 0.42 * evaluateDeepSkyCloudNoise2d(localCoordinates * 240.0 + float2(5.1, 2.3));
        const float trapeziumCore = 0.38 * exp(-(distanceRadians * distanceRadians) / (2.0 * 0.0026 * 0.0026));
        radiance += float3(0.86, 0.94, 1.06) * trapeziumCore +
                    float3(0.68, 0.86, 1.02) * (0.095 * exp(-distanceRadians / 0.0028) * wispModulation) +
                    float3(0.96, 0.56, 0.74) * (0.032 * exp(-distanceRadians / 0.0068) * wispModulation);
    }

    // Carina Nebula (NGC 3372): l = 287.60 deg, b = -0.63 deg.
    static const float3 carinaCenterUnit = float3(0.302352, -0.953133, -0.010995);
    const float carinaAlignment = dot(galacticDirection, carinaCenterUnit);
    if (carinaAlignment > 0.9990) {
        float3 tangentEast;
        float3 tangentNorth;
        buildDeepSkyTangentFrame(carinaCenterUnit, tangentEast, tangentNorth);
        const float3 offset = galacticDirection - carinaCenterUnit * carinaAlignment;
        const float2 localCoordinates = float2(dot(offset, tangentEast), dot(offset, tangentNorth));
        const float angularRadius = length(localCoordinates);
        const float filamentNoise =
            0.66 + 0.48 * evaluateDeepSkyCloudNoise2d(localCoordinates * 160.0 + float2(7.3, 1.4)) +
            0.24 * evaluateDeepSkyCloudNoise2d(localCoordinates * 340.0 + float2(2.1, 9.7));
        const float carinaDustOffsetScaled = (localCoordinates.y + 0.45 * abs(localCoordinates.x) + 0.0018) / 0.0024;
        const float carinaRadiusScaled = angularRadius / 0.013;
        const float dustBand =
            exp(-(carinaDustOffsetScaled * carinaDustOffsetScaled)) * exp(-(carinaRadiusScaled * carinaRadiusScaled));
        const float dustTransmission = 1.0 - 0.62 * dustBand;
        const float etaCarinaeCore = 0.42 * exp(-(angularRadius * angularRadius) / (2.0 * 0.0028 * 0.0028));
        radiance += (float3(0.98, 0.36, 0.54) * (0.048 * exp(-angularRadius / 0.0095) * filamentNoise) +
                     float3(1.06, 0.68, 0.52) * (0.105 * exp(-angularRadius / 0.0042) * filamentNoise)) *
                    dustTransmission + float3(1.18, 0.92, 0.62) * etaCarinaeCore;
    }

    // Lagoon Nebula (M8): l = 6.01 deg, b = -1.17 deg.
    static const float3 lagoonCenterUnit = float3(0.994296, 0.104680, -0.020419);
    const float lagoonAlignment = dot(galacticDirection, lagoonCenterUnit);
    if (lagoonAlignment > 0.9995) {
        float3 tangentEast;
        float3 tangentNorth;
        buildDeepSkyTangentFrame(lagoonCenterUnit, tangentEast, tangentNorth);
        const float3 offset = galacticDirection - lagoonCenterUnit * lagoonAlignment;
        const float2 localCoordinates = float2(dot(offset, tangentEast), dot(offset, tangentNorth));
        const float ellipticalRadius = length(float2(localCoordinates.x / 0.0080, localCoordinates.y / 0.0054));
        const float cloudTexture =
            0.70 + 0.44 * evaluateDeepSkyCloudNoise2d(localCoordinates * 210.0 + float2(4.4, 6.2));
        const float lagoonRiftScaled = (localCoordinates.x * 0.72 - localCoordinates.y * 0.69) / 0.0020;
        const float lagoonDustRift =
            exp(-(lagoonRiftScaled * lagoonRiftScaled)) *
            exp(-ellipticalRadius * 0.85);
        const float roseNebula = 0.080 * exp(-ellipticalRadius * 1.70) * cloudTexture * (1.0 - 0.52 * lagoonDustRift);
        const float hourglassCore = 0.125 * exp(-length(localCoordinates - float2(-0.0015, 0.0004)) / 0.0028);
        const float ngc6530Core = 0.28 * exp(-dot(localCoordinates - float2(0.0018, -0.0003),
            localCoordinates - float2(0.0018, -0.0003)) / (2.0 * 0.0028 * 0.0028));
        radiance += float3(0.96, 0.46, 0.66) * roseNebula + float3(1.04, 0.76, 0.84) * hourglassCore +
                    float3(0.84, 0.93, 1.08) * ngc6530Core;
    }

    return radiance;
}

float3 evaluateBakedDiffuseDeepSkyObjects(float3 unitGalacticDirection) {
    return evaluateBakedAndromedaAndTriangulum(unitGalacticDirection) +
           evaluateBakedMagellanicClouds(unitGalacticDirection) +
           evaluateBakedEmissionNebulae(unitGalacticDirection);
}
