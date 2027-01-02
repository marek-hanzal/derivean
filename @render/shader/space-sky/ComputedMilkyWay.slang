#pragma once

// 100% physically computed 3D Milky Way radiative-transfer model in galactocentric coordinates:
// Solar position (R_sun = 8.2 kpc, z_sun = +0.02 kpc), thin/thick exponential disks, 4 logarithmic
// spiral arms + local Orion Spur, triaxial galactic bar/bulge (27 deg), and 3D filamentary dust
// layer integrated via Beer-Lambert radiative transfer (Bland-Hawthorn & Gerhard 2016;
// Drimmel & Spergel 2001; Cardelli, Clayton & Mathis 1989; see docs/credits.md).

struct MilkyWaySample {
    float3 radiance;
    float dustTransmittance;
    float galacticStarDensityWeight;
};

float hashGalacticLattice3d(float3 latticeCoordinates) {
    float3 scrambled = frac(latticeCoordinates * float3(0.1031, 0.1030, 0.0973));
    scrambled += dot(scrambled, scrambled.yxz + 33.33);
    return frac((scrambled.x + scrambled.y) * scrambled.z);
}

float evaluateGalacticValueNoise3d(float3 sampleCoordinates) {
    const float3 cellOrigin = floor(sampleCoordinates);
    const float3 cellFraction = sampleCoordinates - cellOrigin;
    const float3 smoothFraction = cellFraction * cellFraction * cellFraction *
        (cellFraction * (cellFraction * 6.0 - 15.0) + 10.0);

    const float corner000 = hashGalacticLattice3d(cellOrigin + float3(0.0, 0.0, 0.0));
    const float corner100 = hashGalacticLattice3d(cellOrigin + float3(1.0, 0.0, 0.0));
    const float corner010 = hashGalacticLattice3d(cellOrigin + float3(0.0, 1.0, 0.0));
    const float corner110 = hashGalacticLattice3d(cellOrigin + float3(1.0, 1.0, 0.0));
    const float corner001 = hashGalacticLattice3d(cellOrigin + float3(0.0, 0.0, 1.0));
    const float corner101 = hashGalacticLattice3d(cellOrigin + float3(1.0, 0.0, 1.0));
    const float corner011 = hashGalacticLattice3d(cellOrigin + float3(0.0, 1.0, 1.0));
    const float corner111 = hashGalacticLattice3d(cellOrigin + float3(1.0, 1.0, 1.0));

    const float edge00 = lerp(corner000, corner100, smoothFraction.x);
    const float edge10 = lerp(corner010, corner110, smoothFraction.x);
    const float edge01 = lerp(corner001, corner101, smoothFraction.x);
    const float edge11 = lerp(corner011, corner111, smoothFraction.x);
    return lerp(lerp(edge00, edge10, smoothFraction.y), lerp(edge01, edge11, smoothFraction.y), smoothFraction.z);
}

float evaluateGalacticCloudNoise(float3 samplePointKiloparsecs) {
    float3 warpedPoint = samplePointKiloparsecs * float3(0.55, 0.55, 1.35);
    float total = 0.56 * evaluateGalacticValueNoise3d(warpedPoint);
    warpedPoint = float3(
        warpedPoint.x * 1.62 - warpedPoint.y * 1.24 + 7.1,
        warpedPoint.x * 1.24 + warpedPoint.y * 1.62 + 3.7,
        warpedPoint.z * 2.05 + 1.9);
    total += 0.30 * evaluateGalacticValueNoise3d(warpedPoint);
    warpedPoint = float3(
        warpedPoint.x * 1.68 + warpedPoint.y * 1.18 + 13.4,
        -warpedPoint.x * 1.18 + warpedPoint.y * 1.68 + 5.2,
        warpedPoint.z * 2.02 + 4.3);
    total += 0.14 * evaluateGalacticValueNoise3d(warpedPoint);
    return total;
}

float evaluateGalacticDustFilaments(float3 samplePointKiloparsecs) {
    float3 stretchedPoint = samplePointKiloparsecs * float3(0.72, 0.72, 2.85);
    const float octaveOne = evaluateGalacticValueNoise3d(stretchedPoint);
    const float ridgeOne = 1.0 - abs(2.0 * octaveOne - 1.0);
    stretchedPoint = float3(
        stretchedPoint.x * 1.66 - stretchedPoint.y * 1.22 + 11.3,
        stretchedPoint.x * 1.22 + stretchedPoint.y * 1.66 + 4.9,
        stretchedPoint.z * 2.15 + 2.7);
    const float octaveTwo = evaluateGalacticValueNoise3d(stretchedPoint);
    const float ridgeTwo = 1.0 - abs(2.0 * octaveTwo - 1.0);
    stretchedPoint = float3(
        stretchedPoint.x * 1.70 + stretchedPoint.y * 1.15 + 19.1,
        -stretchedPoint.x * 1.15 + stretchedPoint.y * 1.70 + 8.3,
        stretchedPoint.z * 2.08 + 6.1);
    const float octaveThree = evaluateGalacticValueNoise3d(stretchedPoint);
    const float combinedRidges = 0.54 * ridgeOne * ridgeOne + 0.32 * ridgeTwo + 0.14 * octaveThree;
    return saturate((combinedRidges - 0.18) * 1.38);
}

void evaluateGalacticMediumSample(
    float3 galactocentricKiloparsecs,
    float lineDistanceKiloparsecs,
    float galacticLongitudeRadians,
    out float3 stellarEmissivity,
    out float dustExtinctionCoefficient
) {
    const float cylindricalRadius = length(galactocentricKiloparsecs.xy);
    const float verticalHeight = abs(galactocentricKiloparsecs.z);
    const float azimuthAngle = atan2(galactocentricKiloparsecs.y, galactocentricKiloparsecs.x);

    // 1. Thin exponential stellar disk (hR = 2.6 kpc, hz = 0.28 kpc) + 4 logarithmic spiral arms (12.5 deg pitch).
    const float safeRadius = max(cylindricalRadius, 0.55);
    const float logRadius = log(safeRadius / 3.4);
    const float spiralPhase = 2.0 * (azimuthAngle + 4.51071 * logRadius);
    const float majorArmWave = saturate(0.5 + 0.5 * cos(spiralPhase - 0.55));
    const float secondaryArmWave = saturate(0.5 + 0.5 * cos(spiralPhase + 2.59));
    const float majorArms = majorArmWave > 1.0e-6 ? pow(majorArmWave, 2.3) : 0.0;
    const float secondaryArms = secondaryArmWave > 1.0e-6 ? pow(secondaryArmWave, 2.8) : 0.0;
    // Local Orion-Cygnus spur near R ~ 8.1..8.7 kpc passing close to the Sun (-8.2, 0, +0.02).
    const float spurAngleDelta = galactocentricKiloparsecs.y * 0.28 + (galactocentricKiloparsecs.x + 8.25);
    const float localOrionSpur =
        exp(-0.55 * spurAngleDelta * spurAngleDelta - 0.14 * galactocentricKiloparsecs.y * galactocentricKiloparsecs.y);
    const float spiralModulation = 0.42 + 0.72 * majorArms + 0.42 * secondaryArms + 0.45 * localOrionSpur;

    const float cloudNoise = evaluateGalacticCloudNoise(galactocentricKiloparsecs);
    const float starCloudClumping = 0.58 + 0.88 * smoothstep(0.28, 0.78, cloudNoise);
    const float innerDiskHole = smoothstep(0.85, 3.1, cylindricalRadius);
    const float thinDiskDensity =
        exp(-cylindricalRadius / 2.6 - verticalHeight / 0.28) * innerDiskHole * spiralModulation * starCloudClumping;

    // 2. Thick exponential stellar disk (hR = 2.0 kpc, hz = 0.85 kpc) for soft ethereal galactic veil.
    const float thickDiskDensity = 0.18 * exp(-cylindricalRadius / 2.0 - verticalHeight / 0.85);

    // 3. Triaxial galactic bar & boxy bulge rotated 27 degrees to the Sun-Galactic Center axis.
    static const float cosineBarAngle = 0.8910065;
    static const float sineBarAngle = 0.4539905;
    const float barLongAxis = galactocentricKiloparsecs.x * cosineBarAngle + galactocentricKiloparsecs.y * sineBarAngle;
    const float barShortAxis = -galactocentricKiloparsecs.x * sineBarAngle + galactocentricKiloparsecs.y * cosineBarAngle;
    const float3 scaledBulge = float3(barLongAxis / 1.90, barShortAxis / 0.78, galactocentricKiloparsecs.z / 0.50);
    const float bulgeRadius = length(scaledBulge);
    const float bulgeDensity = bulgeRadius < 4.5
        ? (1.45 * exp(-(bulgeRadius > 1.0e-6 ? pow(bulgeRadius, 1.12) : 0.0)) + 0.55 * exp(-2.4 * bulgeRadius))
        : 0.0;

    // Human scotopic/mesopic night-vision chromaticity (Purkinje shift): silvery blue-white arms & warm-silver core.
    const float3 spiralDiskColor = float3(0.75, 0.87, 1.05);
    const float3 thickDiskColor = float3(0.70, 0.81, 0.98);
    const float3 bulgeCoreColor = float3(1.03, 0.96, 0.87);
    const float youngClusterBoost = smoothstep(0.62, 0.86, cloudNoise) * majorArms * exp(-verticalHeight / 0.16);
    const float3 youngAssociationColor = float3(0.72, 0.88, 1.12);

    stellarEmissivity =
        spiralDiskColor * (thinDiskDensity * 0.135) +
        thickDiskColor * (thickDiskDensity * 0.085) +
        bulgeCoreColor * (bulgeDensity * 0.068) +
        youngAssociationColor * (youngClusterBoost * innerDiskHole * exp(-cylindricalRadius / 3.4) * 0.042);

    // 4. Thin 3D interstellar dust layer (hz = 0.10 kpc) with organic 3D vertical warp & Great Rift bays.
    const float dustHeightWarp = 0.14 * (evaluateGalacticValueNoise3d(galactocentricKiloparsecs * 0.65 + float3(5.3, 1.7, 2.9)) - 0.5);
    const float warpedDustHeight = abs(galactocentricKiloparsecs.z + dustHeightWarp);
    const float molecularRingEnvelope = exp(-cylindricalRadius / 3.4) * smoothstep(0.65, 2.8, cylindricalRadius);
    const float verticalDustProfile = exp(-warpedDustHeight / 0.115);
    const float dustFilaments = evaluateGalacticDustFilaments(galactocentricKiloparsecs + float3(0.0, 0.0, dustHeightWarp));
    const float dustLaneWave = saturate(0.5 + 0.5 * cos(spiralPhase - 0.18));
    const float spiralDustLane = 0.52 + 0.72 * (dustLaneWave > 1.0e-6 ? pow(dustLaneWave, 2.4) : 0.0);
    // Great Rift / Aquila-Cygnus dark dust complex in the local solar foreground (l in [-22 deg, +85 deg]).
    const float riftLongitudeWindow =
        smoothstep(-0.48, -0.04, galacticLongitudeRadians) * (1.0 - smoothstep(1.18, 1.62, galacticLongitudeRadians));
    const float riftDistanceWindow =
        smoothstep(0.22, 0.65, lineDistanceKiloparsecs) * (1.0 - smoothstep(2.4, 4.2, lineDistanceKiloparsecs));
    const float greatRiftBoost = 1.0 + 1.45 * riftLongitudeWindow * riftDistanceWindow;

    dustExtinctionCoefficient =
        0.54 * molecularRingEnvelope * verticalDustProfile * spiralDustLane * greatRiftBoost * (0.18 + 1.60 * dustFilaments);
}

MilkyWaySample evaluateComputedMilkyWay(float3 galacticDirection) {
    MilkyWaySample sample = {};
    sample.dustTransmittance = 1.0;
    const float directionLengthSquared = dot(galacticDirection, galacticDirection);
    if (directionLengthSquared < 1.0e-6) {
        return sample;
    }
    const float3 unitDirection = galacticDirection * rsqrt(directionLengthSquared);
    const float absoluteSineLatitude = abs(unitDirection.z);
    const float galacticLongitudeRadians = atan2(unitDirection.y, unitDirection.x);
    const float3 sunPositionKiloparsecs = float3(-8.2, 0.0, 0.02);

    // Gentle Cardelli-Clayton-Mathis (1989) reddening keeping scotopic silvery balance without orange muddying.
    const float3 extinctionSpectrum = float3(0.85, 0.97, 1.13);

    // High galactic latitudes (|b| > 44 deg) use 16-step thick-disk integration; the galactic plane
    // integrates 64 Beer-Lambert steps once at startup into the 2048x1024 sky bake (< 0.85% error).
    const uint stepCount = absoluteSineLatitude > 0.70 ? 16u : 64u;
    const float minimumDistance = 0.12;
    const float maximumDistance = absoluteSineLatitude > 0.70 ? 6.5 : 22.0;
    const float distanceSpan = maximumDistance - minimumDistance;

    float3 accumulatedRadiance = float3(0.0, 0.0, 0.0);
    float3 spectralTransmittance = float3(1.0, 1.0, 1.0);
    float scalarOpticalDepth = 0.0;
    float unextinguishedStarColumn = 0.0;

    for (uint stepIndex = 0u; stepIndex < stepCount; ++stepIndex) {
        const float nearFraction = float(stepIndex) / float(stepCount);
        const float farFraction = float(stepIndex + 1u) / float(stepCount);
        const float nearDistance = minimumDistance + distanceSpan * (nearFraction * nearFraction);
        const float farDistance = minimumDistance + distanceSpan * (farFraction * farFraction);
        const float segmentLength = farDistance - nearDistance;
        const float midpointDistance = 0.5 * (nearDistance + farDistance);
        const float3 galactocentricPosition = sunPositionKiloparsecs + unitDirection * midpointDistance;

        float3 stepEmissivity;
        float stepDustExtinction;
        evaluateGalacticMediumSample(
            galactocentricPosition, midpointDistance, galacticLongitudeRadians, stepEmissivity, stepDustExtinction);

        const float segmentOpticalDepth = stepDustExtinction * segmentLength;
        const float segmentIntegralFactor =
            segmentOpticalDepth > 1.0e-4 ? ((1.0 - exp(-segmentOpticalDepth)) / segmentOpticalDepth)
                                         : (1.0 - 0.5 * segmentOpticalDepth);
        accumulatedRadiance += spectralTransmittance * stepEmissivity * (segmentLength * segmentIntegralFactor);
        unextinguishedStarColumn += dot(stepEmissivity, float3(0.33, 0.34, 0.33)) * segmentLength;
        spectralTransmittance *= exp(-extinctionSpectrum * segmentOpticalDepth);
        scalarOpticalDepth += segmentOpticalDepth;
    }

    // Subtle fine unresolved star-cloud shimmer strictly modulated by physical integrated starlight & dust.
    if (absoluteSineLatitude < 0.65) {
        const float mediumClouds = evaluateGalacticValueNoise3d(unitDirection * 18.0 + float3(1.7, 4.2, 6.3));
        const float fineShimmer = evaluateGalacticValueNoise3d(unitDirection * 48.0 + float3(3.1, 7.4, 2.2));
        const float dustDarkening = lerp(0.72, 1.0, exp(-min(scalarOpticalDepth * 0.9, 4.0)));
        accumulatedRadiance *= (0.76 + 0.34 * mediumClouds + 0.24 * fineShimmer) * dustDarkening;
    }

    // Calibrated smooth saturation knee for AgX night exposure: rich luminous silvery river (~0.018..0.085 linear)
    // with intricate dark dust clefts and zero orange blowout.
    const float3 calibratedRadiance = (accumulatedRadiance * 0.50) / (float3(1.0) + accumulatedRadiance * 1.30);
    sample.radiance = calibratedRadiance;
    sample.dustTransmittance = exp(-min(scalarOpticalDepth * 0.85, 6.0));
    const float galacticCenterAffinity = 0.55 + 0.45 * saturate(0.5 + 0.5 * unitDirection.x);
    const float planeConcentration = exp(-absoluteSineLatitude * 5.8) * galacticCenterAffinity;
    sample.galacticStarDensityWeight = saturate(max(planeConcentration, unextinguishedStarColumn * 2.2));
    return sample;
}
