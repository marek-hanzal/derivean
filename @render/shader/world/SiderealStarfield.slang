#pragma once

// The previous Gaussian width at 900 vertical pixels and a 60-degree field of view was 0.45 mrad
// (0.35 × 2 tan(30 degrees) / 900). Keep its angular second moment and integrated radiance with a
// separable tent image-plane point spread. The half-pixel minimum smoothly redistributes subpixel
// stars. The pixel average is the integral over the square pixel (Pharr et al. 2023, see docs/credits.md).
static const float starSigmaRadians = 0.00045;
static const float starAngularHalfWidthRadians = 2.449489743 * starSigmaRadians;
static const float starRadianceSolidAngle = 6.283185307 * starSigmaRadians * starSigmaRadians;
static const float radiansToCubeFaceCoordinate = 0.6366197724;

struct SiderealStarPixel {
    float3 rightProjectionNumerator;
    float3 downProjectionNumerator;
    float3 projectionDenominator;
    float2 profileHalfWidthPixels;
};

float projectedStarPixelSolidAngle(
    float3 centerRay, float3 rightPerPixel, float3 downPerPixel, float absoluteDeterminant
) {
    const float3 halfRight = 0.5 * rightPerPixel;
    const float3 halfDown = 0.5 * downPerPixel;
    const float3 upperLeft = centerRay - halfRight - halfDown;
    const float3 upperRight = centerRay + halfRight - halfDown;
    const float3 lowerRight = centerRay + halfRight + halfDown;
    const float3 lowerLeft = centerRay - halfRight + halfDown;
    const float4 inverseLengths = rsqrt(float4(
        dot(upperLeft, upperLeft), dot(upperRight, upperRight),
        dot(lowerRight, lowerRight), dot(lowerLeft, lowerLeft)
    ));
    const float3 unitUpperLeft = upperLeft * inverseLengths.x;
    const float3 unitUpperRight = upperRight * inverseLengths.y;
    const float3 unitLowerRight = lowerRight * inverseLengths.z;
    const float3 unitLowerLeft = lowerLeft * inverseLengths.w;

    // Each ray triangle uses van Oosterom & Strackee (1983), see docs/credits.md.
    // Both unnormalized triple products equal the pixel determinant in magnitude. Reuse it to
    // avoid crossing nearly parallel unit corner rays, which can lose precision at high resolutions.
    const float diagonalDenominator = 1.0 + dot(unitUpperLeft, unitLowerRight);
    const float upperDenominator = diagonalDenominator +
        dot(unitUpperLeft, unitUpperRight) + dot(unitUpperRight, unitLowerRight);
    const float lowerDenominator = diagonalDenominator +
        dot(unitUpperLeft, unitLowerLeft) + dot(unitLowerLeft, unitLowerRight);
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
    // An unnormalized source ray suffices for the homogeneous screen projection below.
    switch (faceIdentifier) {
    case 0u: return float3(1.0, tangentCoordinates.y, -tangentCoordinates.x);
    case 1u: return float3(-1.0, tangentCoordinates.y, tangentCoordinates.x);
    case 2u: return float3(tangentCoordinates.x, 1.0, -tangentCoordinates.y);
    case 3u: return float3(tangentCoordinates.x, -1.0, tangentCoordinates.y);
    case 4u: return float3(tangentCoordinates.x, tangentCoordinates.y, 1.0);
    default: return float3(-tangentCoordinates.x, tangentCoordinates.y, -1.0);
    }
}

// Cumulative area under the unit-area tent. Differences telescope across a pixel row.
float2 cumulativeStarTentArea(float2 edge, float2 halfWidthPixels) {
    const float2 normalizedEdge = clamp(edge / halfWidthPixels, -1.0, 1.0);
    const float2 remainingWidth = 1.0 - abs(normalizedEdge);
    return 0.5 + 0.5 * sign(normalizedEdge) * (1.0 - remainingWidth * remainingWidth);
}

float3 evaluateSiderealStarLayer(
    SiderealStarPixel pixel,
    uint faceIdentifier,
    float2 lowerFaceCoordinates,
    float2 upperFaceCoordinates,
    int cellsPerCubeFace,
    float cellOccupancyProbability,
    float peakStarRadiance,
    float layerSeedOffset
) {
    // Stars are seeded between 0.22 and 0.78 of their owning cell on each axis.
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
            const float2 offsetPixels = float2(
                dot(starDirection, pixel.rightProjectionNumerator),
                dot(starDirection, pixel.downProjectionNumerator)
            ) / denominator;
            if (any(abs(offsetPixels) >= pixel.profileHalfWidthPixels + 0.5)) continue;
            const float2 coverage =
                cumulativeStarTentArea(offsetPixels + 0.5, pixel.profileHalfWidthPixels) -
                cumulativeStarTentArea(offsetPixels - 0.5, pixel.profileHalfWidthPixels);

            const float3 secondaryHash = hashStarCellToUnitTriple(float3(cell + 19.0, faceAndSeed + 11.0));
            const float magnitudeScale = pow(secondaryHash.x, 2.6);
            const float spectralClassSample = secondaryHash.y;
            float3 spectralTint = float3(1.00, 0.98, 0.95);
            if (spectralClassSample < 0.22) {
                spectralTint = lerp(float3(0.70, 0.83, 1.00), float3(0.88, 0.94, 1.00), spectralClassSample / 0.22);
            } else if (spectralClassSample > 0.65) {
                spectralTint = lerp(float3(1.00, 0.94, 0.84), float3(1.00, 0.76, 0.54), (spectralClassSample - 0.65) / 0.35);
            }
            radiance += spectralTint * (coverage.x * coverage.y * magnitudeScale * peakStarRadiance);
        }
    }
    return radiance;
}

float3 evaluateSiderealStarfield(float3 celestialRay, float3 rayRightPerPixel, float3 rayDownPerPixel) {
    const float3 projectionNormal = cross(rayRightPerPixel, rayDownPerPixel);
    const float projectionArea = length(projectionNormal);
    const float determinant = dot(projectionNormal, celestialRay);
    if (projectionArea <= 0.0 || determinant == 0.0) return float3(0.0, 0.0, 0.0);

    const float orientation = sign(determinant);
    const float planeDepth = abs(determinant) / projectionArea;
    const float2 rayLengthPerPixel = float2(length(rayRightPerPixel), length(rayDownPerPixel));
    SiderealStarPixel pixel;
    pixel.rightProjectionNumerator = cross(rayDownPerPixel, celestialRay) * orientation;
    pixel.downProjectionNumerator = cross(celestialRay, rayRightPerPixel) * orientation;
    pixel.projectionDenominator = projectionNormal * orientation;
    pixel.profileHalfWidthPixels = max(0.5, starAngularHalfWidthRadians * planeDepth / rayLengthPerPixel);

    // Enclose the rectangular pixel expanded by the profile's support with a conservative spherical cap.
    // Rays within that rectangle differ from the center ray by at most this ratio of lengths. The
    // tangent to that bounding ball gives the maximum angle, whose chord is computed without trig.
    const float rayLength = length(celestialRay);
    const float rayChangeRatio = dot(rayLengthPerPixel, pixel.profileHalfWidthPixels + 0.5) / rayLength;
    const float directionChord = rayChangeRatio < 1.0
        ? rayChangeRatio * sqrt(2.0 / (1.0 + sqrt(1.0 - rayChangeRatio * rayChangeRatio)))
        : 2.0;
    const float3 celestialDirection = celestialRay / rayLength;
    const float dominantDirection = max(max(abs(celestialDirection.x), abs(celestialDirection.y)), abs(celestialDirection.z));

    float3 radiance = float3(0.0, 0.0, 0.0);
    for (uint faceIdentifier = 0u; faceIdentifier < 6u; ++faceIdentifier) {
        const float3 faceDirection = projectOntoStarCubeFace(celestialDirection, faceIdentifier);
        // Neither the signed face component nor the dominant component can change by more than the chord.
        if (dominantDirection - faceDirection.z > 2.0 * directionChord) continue;
        const float2 projectedLengthSquared =
            faceDirection.xy * faceDirection.xy + faceDirection.z * faceDirection.z;
        const float2 gapSquared = projectedLengthSquared - directionChord * directionChord;
        const float2 angle = atan2(faceDirection.xy, faceDirection.z);
        // The chord bounds the shift of the projected ray in both angle planes. The tangent of
        // their maximum angular deviation is a conservative upper bound on the angle itself.
        const float2 angleReach = select(
            gapSquared > 1.0e-8, directionChord * rsqrt(max(gapSquared, 1.0e-8)), 3.141592654
        );
        const float2 lowerFaceCoordinates = (angle - angleReach) * radiansToCubeFaceCoordinate + 0.5;
        const float2 upperFaceCoordinates = (angle + angleReach) * radiansToCubeFaceCoordinate + 0.5;
        radiance += evaluateSiderealStarLayer(pixel, faceIdentifier, lowerFaceCoordinates, upperFaceCoordinates,
            64, 0.065, 0.65, 0.0);
        radiance += evaluateSiderealStarLayer(pixel, faceIdentifier, lowerFaceCoordinates, upperFaceCoordinates,
            136, 0.050, 0.22, 37.0);
    }
    if (!any(radiance > 0.0)) return radiance;
    const float pixelSolidAngle = projectedStarPixelSolidAngle(
        celestialRay, rayRightPerPixel, rayDownPerPixel, abs(determinant)
    );
    return radiance * (starRadianceSolidAngle / pixelSolidAngle);
}
