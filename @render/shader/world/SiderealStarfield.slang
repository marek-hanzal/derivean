#pragma once

// Cohesive solid-angle-conserving sidereal starfield with physical Pogson HDR dynamic range,
// circular Moffat optical glare PSF, and whisper-subtle ocular lens-suture diffraction on
// 1st-magnitude beacon stars (Moffat 1969; Spencer et al. 1995; Pharr et al. 2023;
// van Oosterom & Strackee 1983; see docs/credits.md).
static const float starSigmaRadians = 0.00046;
static const float starAngularHalfWidthRadians = 2.449489743 * starSigmaRadians;
static const float starRadianceSolidAngle = 6.283185307 * starSigmaRadians * starSigmaRadians;
static const float radiansToCubeFaceCoordinate = 0.6366197724;

struct SiderealStarPixel {
    float3 rightProjectionNumerator;
    float3 downProjectionNumerator;
    float3 projectionDenominator;
    float2 profileHalfWidthPixels;
    float pixelAngleRadians;
};

float projectedStarPixelSolidAngle(float3 centerRay, float3 rightPerPixel, float3 downPerPixel, float absoluteDeterminant) {
    const float3 halfRight = 0.5 * rightPerPixel;
    const float3 halfDown = 0.5 * downPerPixel;
    const float3 upperLeft = centerRay - halfRight - halfDown;
    const float3 upperRight = centerRay + halfRight - halfDown;
    const float3 lowerRight = centerRay + halfRight + halfDown;
    const float3 lowerLeft = centerRay - halfRight + halfDown;
    const float4 inverseLengths = rsqrt(float4(dot(upperLeft, upperLeft), dot(upperRight, upperRight),
        dot(lowerRight, lowerRight), dot(lowerLeft, lowerLeft)));
    const float3 unitUpperLeft = upperLeft * inverseLengths.x;
    const float3 unitUpperRight = upperRight * inverseLengths.y;
    const float3 unitLowerRight = lowerRight * inverseLengths.z;
    const float3 unitLowerLeft = lowerLeft * inverseLengths.w;
    const float diagonalDenominator = 1.0 + dot(unitUpperLeft, unitLowerRight);
    const float upperDenominator = diagonalDenominator + dot(unitUpperLeft, unitUpperRight) + dot(unitUpperRight, unitLowerRight);
    const float lowerDenominator = diagonalDenominator + dot(unitUpperLeft, unitLowerLeft) + dot(unitLowerLeft, unitLowerRight);
    const float diagonalNumerator = absoluteDeterminant * inverseLengths.x * inverseLengths.z;
    return 2.0 * (atan2(diagonalNumerator * inverseLengths.y, upperDenominator) +
        atan2(diagonalNumerator * inverseLengths.w, lowerDenominator));
}

float3 hashStarCellToUnitTriple(float3 inputCoordinates) {
    float3 scrambled = frac(inputCoordinates * float3(0.1031, 0.1030, 0.0973));
    scrambled += dot(scrambled, scrambled.yxz + 33.33);
    return frac((scrambled.xxy + scrambled.yxx) * scrambled.zyx);
}

float3 projectOntoStarCubeFace(float3 direction, uint faceIdentifier) {
    switch (faceIdentifier) {
    case 0u: return float3(-direction.z, direction.y, direction.x);
    case 1u: return float3(direction.z, direction.y, -direction.x);
    case 2u: return float3(direction.x, -direction.z, direction.y);
    case 3u: return float3(direction.x, direction.z, -direction.y);
    case 4u: return float3(direction.x, direction.y, direction.z);
    default: return float3(-direction.x, direction.y, -direction.z);
    }
}

float3 reconstructStarDirection(uint faceIdentifier, float2 equalAngleCoordinates) {
    const float2 tangentCoordinates = tan((equalAngleCoordinates - 0.5) / radiansToCubeFaceCoordinate);
    switch (faceIdentifier) {
    case 0u: return float3(1.0, tangentCoordinates.y, -tangentCoordinates.x);
    case 1u: return float3(-1.0, tangentCoordinates.y, tangentCoordinates.x);
    case 2u: return float3(tangentCoordinates.x, 1.0, -tangentCoordinates.y);
    case 3u: return float3(tangentCoordinates.x, -1.0, tangentCoordinates.y);
    case 4u: return float3(tangentCoordinates.x, tangentCoordinates.y, 1.0);
    default: return float3(-tangentCoordinates.x, tangentCoordinates.y, -1.0);
    }
}

float3 evaluatePlanckianStarTint(float spectralSample, float hotStarFraction) {
    if (spectralSample < hotStarFraction) {
        return lerp(float3(0.56, 0.77, 1.16), float3(0.88, 0.94, 1.04), spectralSample / max(hotStarFraction, 0.01));
    }
    if (spectralSample > 0.66) {
        return lerp(float3(1.06, 0.92, 0.72), float3(1.14, 0.62, 0.36), (spectralSample - 0.66) / 0.34);
    }
    return float3(0.97, 0.97, 1.00);
}

float2 cumulativeStarTentArea(float2 edge, float2 halfWidthPixels) {
    const float2 normalizedEdge = clamp(edge / halfWidthPixels, -1.0, 1.0);
    const float2 remainingWidth = 1.0 - abs(normalizedEdge);
    return 0.5 + 0.5 * sign(normalizedEdge) * (1.0 - remainingWidth * remainingWidth);
}

void computeCubeFaceSearchBounds(
    float3 faceDirection, float directionChord, out float2 lowerFaceCoordinates, out float2 upperFaceCoordinates
) {
    const float2 projectedLengthSquared = faceDirection.xy * faceDirection.xy + faceDirection.z * faceDirection.z;
    const float2 gapSquared = projectedLengthSquared - directionChord * directionChord;
    const float2 angle = atan2(faceDirection.xy, faceDirection.z);
    const float2 angleReach = select(gapSquared > 1.0e-8, directionChord * rsqrt(max(gapSquared, 1.0e-8)), 3.141592654);
    lowerFaceCoordinates = (angle - angleReach) * radiansToCubeFaceCoordinate + 0.5;
    upperFaceCoordinates = (angle + angleReach) * radiansToCubeFaceCoordinate + 0.5;
}

float3 evaluateSiderealStarLayer(
    SiderealStarPixel pixel, uint faceIdentifier, float2 lowerFaceCoordinates, float2 upperFaceCoordinates,
    int cellsPerCubeFace, float cellOccupancyProbability, float peakStarRadiance, float layerSeedOffset,
    float hotStarFraction, float magnitudeExponent
) {
    const int2 firstCell = max(int2(ceil(lowerFaceCoordinates * cellsPerCubeFace - 0.78)), 0);
    const int2 lastCell = min(int2(floor(upperFaceCoordinates * cellsPerCubeFace - 0.22)), cellsPerCubeFace - 1);
    const float faceAndSeed = float(faceIdentifier) + layerSeedOffset;
    float3 radiance = float3(0.0, 0.0, 0.0);
    for (int row = firstCell.y; row <= lastCell.y; ++row) {
        for (int column = firstCell.x; column <= lastCell.x; ++column) {
            const float2 cell = float2(column, row);
            const float3 primaryHash = hashStarCellToUnitTriple(float3(cell, faceAndSeed));
            if (primaryHash.x >= cellOccupancyProbability) continue;
            const float2 starCoordinates = (cell + 0.22 + 0.56 * primaryHash.yz) / float(cellsPerCubeFace);
            const float3 starDirection = reconstructStarDirection(faceIdentifier, starCoordinates);
            const float denominator = dot(starDirection, pixel.projectionDenominator);
            if (denominator <= 0.0) continue;
            const float2 offsetPixels = float2(dot(starDirection, pixel.rightProjectionNumerator),
                dot(starDirection, pixel.downProjectionNumerator)) / denominator;
            if (any(abs(offsetPixels) >= pixel.profileHalfWidthPixels + 0.5)) continue;
            const float2 tentCoverage = cumulativeStarTentArea(offsetPixels + 0.5, pixel.profileHalfWidthPixels) -
                cumulativeStarTentArea(offsetPixels - 0.5, pixel.profileHalfWidthPixels);
            const float radialPixels = length(offsetPixels);
            const float circularCore = exp(-radialPixels * radialPixels / (2.0 * 0.56 * 0.56));
            const float profileWeight = lerp(tentCoverage.x * tentCoverage.y, circularCore * 0.62, 0.45);
            const float3 secondaryHash = hashStarCellToUnitTriple(float3(cell + 19.0, faceAndSeed + 11.0));
            const float magnitudeScale = pow(secondaryHash.x, magnitudeExponent);
            radiance += evaluatePlanckianStarTint(secondaryHash.y, hotStarFraction) *
                (profileWeight * magnitudeScale * peakStarRadiance);
        }
    }
    return radiance;
}

float3 evaluateBrightBeaconStarLayer(
    SiderealStarPixel pixel, uint faceIdentifier, float2 lowerFaceCoordinates, float2 upperFaceCoordinates,
    float cellOccupancyProbability, float foregroundTransmission, float haloCutoffPixels
) {
    static const int beaconCellsPerCubeFace = 28;
    const int2 firstCell = max(int2(ceil(lowerFaceCoordinates * beaconCellsPerCubeFace - 0.78)), 0);
    const int2 lastCell = min(int2(floor(upperFaceCoordinates * beaconCellsPerCubeFace - 0.22)), beaconCellsPerCubeFace - 1);
    const float faceAndSeed = float(faceIdentifier) + 211.0;
    float3 radiance = float3(0.0, 0.0, 0.0);
    for (int row = firstCell.y; row <= lastCell.y; ++row) {
        for (int column = firstCell.x; column <= lastCell.x; ++column) {
            const float2 cell = float2(column, row);
            const float3 primaryHash = hashStarCellToUnitTriple(float3(cell, faceAndSeed));
            if (primaryHash.x >= cellOccupancyProbability) continue;
            const float2 starCoordinates = (cell + 0.22 + 0.56 * primaryHash.yz) / float(beaconCellsPerCubeFace);
            const float3 starDirection = reconstructStarDirection(faceIdentifier, starCoordinates);
            const float denominator = dot(starDirection, pixel.projectionDenominator);
            if (denominator <= 0.0) continue;
            const float2 offsetPixels = float2(dot(starDirection, pixel.rightProjectionNumerator),
                dot(starDirection, pixel.downProjectionNumerator)) / denominator;
            const float radialPixels = length(offsetPixels);
            if (radialPixels >= haloCutoffPixels) continue;

            const float3 secondaryHash = hashStarCellToUnitTriple(float3(cell + 29.0, faceAndSeed + 17.0));
            const float beaconBrightness = (1.55 + 6.0 * pow(secondaryHash.x, 2.8)) * foregroundTransmission;
            const float3 spectralTint = evaluatePlanckianStarTint(secondaryHash.y, 0.34);
            const float normalizedCutoff = saturate(radialPixels / haloCutoffPixels);
            const float smoothWindow = (1.0 - normalizedCutoff * normalizedCutoff) * (1.0 - normalizedCutoff * normalizedCutoff);
            const float coreSigmaPixels = max(0.62, 0.00058 / max(pixel.pixelAngleRadians, 1.0e-5));
            const float coreWeight = exp(-(radialPixels * radialPixels) / (2.0 * coreSigmaPixels * coreSigmaPixels));
            const float moffatScalePixels = max(1.05, 0.00105 / max(pixel.pixelAngleRadians, 1.0e-5));
            const float moffatRatio = radialPixels / moffatScalePixels;
            const float moffatSkirt = 0.20 * smoothWindow / pow(1.0 + moffatRatio * moffatRatio, 1.35);

            float ocularGlint = 0.0;
            if (beaconBrightness > 3.0 && radialPixels > 0.35) {
                const float starAzimuth = atan2(offsetPixels.y, offsetPixels.x);
                const float sixLobeSpike = pow(saturate(0.5 + 0.5 * cos(6.0 * starAzimuth + secondaryHash.z * 1.0471975)), 22.0);
                const float spikeEnvelope = exp(-radialPixels / (moffatScalePixels * 2.0)) * smoothstep(0.45, 1.35, radialPixels);
                ocularGlint = 0.042 * saturate((beaconBrightness - 3.0) / 4.2) * sixLobeSpike * spikeEnvelope * smoothWindow;
            }
            radiance += spectralTint * (beaconBrightness * (coreWeight + moffatSkirt + ocularGlint));
        }
    }
    return radiance;
}

float3 evaluateSiderealStarfield(
    float3 celestialRay, float3 rayRightPerPixel, float3 rayDownPerPixel,
    float galacticStarDensityWeight = 0.0, float galacticDustTransmittance = 1.0
) {
    const float3 projectionNormal = cross(rayRightPerPixel, rayDownPerPixel);
    const float projectionArea = length(projectionNormal);
    const float determinant = dot(projectionNormal, celestialRay);
    if (projectionArea <= 0.0 || determinant == 0.0) return float3(0.0, 0.0, 0.0);

    const float orientation = sign(determinant);
    const float planeDepth = abs(determinant) / projectionArea;
    const float2 rayLengthPerPixel = float2(length(rayRightPerPixel), length(rayDownPerPixel));
    const float rayLength = length(celestialRay);
    const float pixelAngleRadians = max(rayLengthPerPixel.x, rayLengthPerPixel.y) / rayLength;
    SiderealStarPixel pixel;
    pixel.rightProjectionNumerator = cross(rayDownPerPixel, celestialRay) * orientation;
    pixel.downProjectionNumerator = cross(celestialRay, rayRightPerPixel) * orientation;
    pixel.projectionDenominator = projectionNormal * orientation;
    pixel.profileHalfWidthPixels = max(0.5, starAngularHalfWidthRadians * planeDepth / rayLengthPerPixel);
    pixel.pixelAngleRadians = pixelAngleRadians;

    const float rayChangeRatio = dot(rayLengthPerPixel, pixel.profileHalfWidthPixels + 0.5) / rayLength;
    const float directionChord = rayChangeRatio < 1.0
        ? rayChangeRatio * sqrt(2.0 / (1.0 + sqrt(1.0 - rayChangeRatio * rayChangeRatio))) : 2.0;
    const float haloCutoffPixels = clamp(0.0052 / max(pixelAngleRadians, 1.0e-5), 3.5, 9.0);
    const float beaconChangeRatio = dot(rayLengthPerPixel, float2(haloCutoffPixels, haloCutoffPixels)) / rayLength;
    const float beaconChord = beaconChangeRatio < 1.0
        ? beaconChangeRatio * sqrt(2.0 / (1.0 + sqrt(1.0 - beaconChangeRatio * beaconChangeRatio))) : 2.0;

    const float3 celestialDirection = celestialRay / rayLength;
    const float dominantDirection = max(max(abs(celestialDirection.x), abs(celestialDirection.y)), abs(celestialDirection.z));
    const float clampedGalacticWeight = saturate(galacticStarDensityWeight);
    const float clampedDustTransmittance = saturate(galacticDustTransmittance);
    const float foregroundTransmission = lerp(0.55, 1.0, clampedDustTransmittance);
    const float galacticCloudTransmission = lerp(0.14, 1.0, clampedDustTransmittance);
    const float beaconOccupancy = 0.036 + 0.032 * clampedGalacticWeight;
    const float denseBandOccupancy = 0.050 + 0.34 * clampedGalacticWeight;
    const float fineBandOccupancy = 0.025 + 0.30 * clampedGalacticWeight * clampedGalacticWeight;

    float3 integratedStarRadiance = float3(0.0, 0.0, 0.0);
    float3 beaconRadiance = float3(0.0, 0.0, 0.0);
    for (uint faceIdentifier = 0u; faceIdentifier < 6u; ++faceIdentifier) {
        const float3 faceDirection = projectOntoStarCubeFace(celestialDirection, faceIdentifier);
        if (dominantDirection - faceDirection.z <= 2.0 * beaconChord) {
            float2 beaconLower;
            float2 beaconUpper;
            computeCubeFaceSearchBounds(faceDirection, beaconChord, beaconLower, beaconUpper);
            beaconRadiance += evaluateBrightBeaconStarLayer(
                pixel, faceIdentifier, beaconLower, beaconUpper, beaconOccupancy, foregroundTransmission, haloCutoffPixels);
        }
        if (dominantDirection - faceDirection.z > 2.0 * directionChord) continue;
        float2 lowerFaceCoordinates;
        float2 upperFaceCoordinates;
        computeCubeFaceSearchBounds(faceDirection, directionChord, lowerFaceCoordinates, upperFaceCoordinates);
        integratedStarRadiance += evaluateSiderealStarLayer(pixel, faceIdentifier, lowerFaceCoordinates, upperFaceCoordinates,
            92, 0.058, 1.95 * foregroundTransmission, 0.0, 0.28, 2.25);
        integratedStarRadiance += evaluateSiderealStarLayer(pixel, faceIdentifier, lowerFaceCoordinates, upperFaceCoordinates,
            172, 0.052, 0.52 * foregroundTransmission, 37.0, 0.26, 2.50);
        if (clampedGalacticWeight > 0.02) {
            integratedStarRadiance += evaluateSiderealStarLayer(pixel, faceIdentifier, lowerFaceCoordinates, upperFaceCoordinates,
                236, denseBandOccupancy, 0.44 * galacticCloudTransmission, 79.0, 0.36, 2.40);
            integratedStarRadiance += evaluateSiderealStarLayer(pixel, faceIdentifier, lowerFaceCoordinates, upperFaceCoordinates,
                340, fineBandOccupancy, 0.21 * galacticCloudTransmission, 131.0, 0.38, 2.55);
        }
    }
    float3 totalRadiance = beaconRadiance;
    if (any(integratedStarRadiance > 0.0)) {
        const float pixelSolidAngle = projectedStarPixelSolidAngle(celestialRay, rayRightPerPixel, rayDownPerPixel, abs(determinant));
        totalRadiance += integratedStarRadiance * (starRadianceSolidAngle / pixelSolidAngle);
    }
    return totalRadiance;
}
