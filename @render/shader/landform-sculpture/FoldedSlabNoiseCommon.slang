// Pure mathematical deterministic 2D lattice noise, smooth extrema, single-pass cellular ridge/couloir primitives,
// and staggered interlocking inclined planar slab unions (zero named geological entities).
#pragma once

uint hashSculptureUnsigned(uint value) {
    uint state = value * 747796405u + 2891336453u;
    uint word = ((state >> ((state >> 28u) + 4u)) ^ state) * 277803737u;
    return (word >> 22u) ^ word;
}

float hashLatticeCellUnit(int2 cellCoordinate, uint seedSalt) {
    const uint mixed = hashSculptureUnsigned(uint(cellCoordinate.x) ^ seedSalt) ^
                       (hashSculptureUnsigned(uint(cellCoordinate.y) * 374761393u + seedSalt));
    return float(hashSculptureUnsigned(mixed) & 0x00FFFFFFu) * (1.0 / 16777215.0);
}

float2 hashLatticeCellUnitPair(int2 cellCoordinate, uint seedSalt) {
    const uint firstHash = hashSculptureUnsigned(
        uint(cellCoordinate.x) * 1664525u ^ uint(cellCoordinate.y) * 1013904223u ^ seedSalt);
    const uint secondHash = hashSculptureUnsigned(firstHash ^ 0x9E3779B9u);
    return float2(float(firstHash & 0x00FFFFFFu) * (1.0 / 16777215.0),
                  float(secondHash & 0x00FFFFFFu) * (1.0 / 16777215.0));
}

float evaluateQuinticInterpolationWeight(float fraction) {
    return fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
}

float evaluateSmoothMaximum(float firstValue, float secondValue, float smoothingRadius) {
    const float safeRadius = max(smoothingRadius, 1.0e-4);
    const float blendFraction = saturate(0.5 + 0.5 * (secondValue - firstValue) / safeRadius);
    return lerp(firstValue, secondValue, blendFraction) + safeRadius * blendFraction * (1.0 - blendFraction);
}

float evaluateSmoothMinimum(float firstValue, float secondValue, float smoothingRadius) {
    const float safeRadius = max(smoothingRadius, 1.0e-4);
    const float blendFraction = saturate(0.5 + 0.5 * (secondValue - firstValue) / safeRadius);
    return lerp(secondValue, firstValue, blendFraction) - safeRadius * blendFraction * (1.0 - blendFraction);
}

float evaluateBeveledAbsolute(float value, float bevelWidth) {
    return sqrt(value * value + bevelWidth * bevelWidth) - bevelWidth;
}

float evaluateSculptureValueNoise2D(float2 coordinates, uint seedSalt) {
    const float2 cellFloor = floor(coordinates);
    const int2 baseCell = int2(cellFloor);
    const float2 localFraction = coordinates - cellFloor;
    const float2 weights = float2(evaluateQuinticInterpolationWeight(localFraction.x),
                                  evaluateQuinticInterpolationWeight(localFraction.y));

    const float corner00 = hashLatticeCellUnit(baseCell + int2(0, 0), seedSalt) * 2.0 - 1.0;
    const float corner10 = hashLatticeCellUnit(baseCell + int2(1, 0), seedSalt) * 2.0 - 1.0;
    const float corner01 = hashLatticeCellUnit(baseCell + int2(0, 1), seedSalt) * 2.0 - 1.0;
    const float corner11 = hashLatticeCellUnit(baseCell + int2(1, 1), seedSalt) * 2.0 - 1.0;

    const float bottomRow = lerp(corner00, corner10, weights.x);
    const float topRow = lerp(corner01, corner11, weights.x);
    return lerp(bottomRow, topRow, weights.y);
}

float evaluateSculptureFractalNoise2D(float2 coordinates, uint octaveCount, uint seedSalt) {
    float accumulator = 0.0;
    float amplitude = 0.5;
    float totalAmplitude = 0.0;
    float2 rotatedCoordinates = coordinates;
    [loop]
    for (uint octaveIndex = 0u; octaveIndex < octaveCount; ++octaveIndex) {
        accumulator += amplitude * evaluateSculptureValueNoise2D(rotatedCoordinates, seedSalt + octaveIndex * 19349663u);
        totalAmplitude += amplitude;
        rotatedCoordinates = float2(rotatedCoordinates.x * 1.62 - rotatedCoordinates.y * 1.24,
                                    rotatedCoordinates.x * 1.24 + rotatedCoordinates.y * 1.62);
        amplitude *= 0.5;
    }
    return accumulator / max(totalAmplitude, 1.0e-5);
}

struct CellularCrestFieldSample {
    float nearestFeatureDistance;
    float edgeDistanceToBoundary;
    float tripleJunctionWeight;
    float nearestCellHash;
};

// Single-pass 2D Voronoi F2-F1 cellular ridge/chute edge distance and F3-F1 trihedral horn weight.
CellularCrestFieldSample evaluateCellularCrestField2D(float2 coordinates, float jitterStrength, uint seedSalt) {
    const float2 cellFloor = floor(coordinates);
    const int2 baseCell = int2(cellFloor);
    const float2 localOffset = coordinates - cellFloor;

    float nearestSquaredDistance = 1.0e9;
    float secondSquaredDistance = 1.0e9;
    float thirdSquaredDistance = 1.0e9;
    float nearestHash = 0.0;

    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const int2 neighborCell = baseCell + int2(offsetX, offsetY);
            const float2 cellJitter = hashLatticeCellUnitPair(neighborCell, seedSalt);
            const float2 featureOffset = float2(float(offsetX), float(offsetY)) +
                                         lerp(float2(0.5, 0.5), cellJitter, jitterStrength) - localOffset;
            const float distanceSquared = dot(featureOffset, featureOffset);
            if (distanceSquared < nearestSquaredDistance) {
                thirdSquaredDistance = secondSquaredDistance;
                secondSquaredDistance = nearestSquaredDistance;
                nearestSquaredDistance = distanceSquared;
                nearestHash = cellJitter.x;
            } else if (distanceSquared < secondSquaredDistance) {
                thirdSquaredDistance = secondSquaredDistance;
                secondSquaredDistance = distanceSquared;
            } else if (distanceSquared < thirdSquaredDistance) {
                thirdSquaredDistance = distanceSquared;
            }
        }
    }

    const float nearestDistance = sqrt(max(nearestSquaredDistance, 0.0));
    const float secondDistance = sqrt(max(secondSquaredDistance, 0.0));
    const float thirdDistance = sqrt(max(thirdSquaredDistance, 0.0));

    CellularCrestFieldSample result;
    result.nearestFeatureDistance = nearestDistance;
    result.edgeDistanceToBoundary = max(secondDistance - nearestDistance, 0.0);
    result.tripleJunctionWeight = saturate(1.0 - max(thirdDistance - nearestDistance, 0.0) * 1.9);
    result.nearestCellHash = nearestHash;
    return result;
}

// Evaluates bold, organically staggered, overlapping tilted triangular stone slabs via 3x3 neighborhood union.
// Each plate features a broad planar dip-slope leaning at ~32-44 deg, a steep angular scarp cliff on the opposite side,
// randomized per-plate strike yaw (+/-14 deg), and sharp faceted triangular wings so slabs interlock naturally.
void evaluateOverlappingTiltedSlabField(float alongStrikeMeters, float acrossStrikeMeters, float strikeSpacingMeters,
                                        float dipSpacingMeters, float dipWidthRatio, float scarpWidthRatio,
                                        float slabPeakHeightMeters, uint seedSalt, out float slabHeightMetersOut,
                                        out float scarpEdgeMaskOut) {
    const float normalizedAlong = alongStrikeMeters / max(strikeSpacingMeters, 1.0);
    const float normalizedAcross = acrossStrikeMeters / max(dipSpacingMeters, 1.0);
    const int baseRow = int(floor(normalizedAcross));
    const int baseColumn = int(floor(normalizedAlong));

    float maximumSlabHeight = 0.0;
    float maximumScarpEdge = 0.0;

    [unroll]
    for (int rowDelta = -1; rowDelta <= 1; ++rowDelta) {
        const int rowIndex = baseRow + rowDelta;
        [unroll]
        for (int columnDelta = -1; columnDelta <= 1; ++columnDelta) {
            const int columnIndex = baseColumn + columnDelta;
            const float2 jitterPosition = hashLatticeCellUnitPair(int2(columnIndex, rowIndex), seedSalt);
            const float2 jitterShape = hashLatticeCellUnitPair(int2(columnIndex * 7 + 11, rowIndex * 5 - 3), seedSalt ^ 0x6A09E6u);

            const float centerAlong = float(columnIndex) + 0.14 + jitterPosition.x * 0.72;
            const float centerAcross = float(rowIndex) + 0.14 + jitterPosition.y * 0.72;

            const float rawDeltaAlong = normalizedAlong - centerAlong;
            const float rawDeltaAcross = normalizedAcross - centerAcross;

            // Organic per-plate strike rotation (+/-15 deg) eliminates stadium-seating row regularity.
            const float yawAngle = (jitterShape.x - 0.5) * 0.52;
            const float cosineYaw = cos(yawAngle);
            const float sineYaw = sin(yawAngle);
            const float localAlong = rawDeltaAlong * cosineYaw + rawDeltaAcross * sineYaw;
            const float localAcross = -rawDeltaAlong * sineYaw + rawDeltaAcross * cosineYaw;

            const float plateDipWidth = dipWidthRatio * lerp(0.82, 1.24, jitterShape.y);
            const float plateScarpWidth = scarpWidthRatio * lerp(0.72, 1.15, jitterPosition.x);
            const float dipRamp = 1.0 + localAcross / max(plateDipWidth, 0.25);
            const float scarpFace = 1.0 - localAcross / max(plateScarpWidth, 0.12);
            const float acrossProfile = evaluateSmoothMinimum(dipRamp, scarpFace, 0.022);

            // Asymmetric angular triangular plate wings along strike (interlocking tilted structural fins).
            const float leftWingSpan = lerp(0.62, 1.05, jitterShape.x);
            const float rightWingSpan = lerp(0.62, 1.05, jitterShape.y);
            const float wingSlope = localAlong < 0.0 ? (-localAlong / leftWingSpan) : (localAlong / rightWingSpan);
            const float beveledWing = sqrt(wingSlope * wingSlope + 0.0005) - 0.022;
            const float strikeTaper = 1.10 - beveledWing;

            // Crisp faceted planar tilted stone plate union with chiseled intersection creases.
            const float plateProfile = saturate(evaluateSmoothMinimum(acrossProfile, strikeTaper, 0.032));
            const float plateScale = lerp(0.56, 1.24, jitterShape.y);
            const float plateElevation = plateProfile * slabPeakHeightMeters * plateScale;
            maximumSlabHeight = evaluateSmoothMaximum(maximumSlabHeight, plateElevation, slabPeakHeightMeters * 0.026);

            const float crestLineWeight = 1.0 - smoothstep(0.0, 0.16, abs(localAcross));
            maximumScarpEdge = max(maximumScarpEdge, crestLineWeight * saturate(plateProfile * 1.45));
        }
    }

    slabHeightMetersOut = maximumSlabHeight;
    scarpEdgeMaskOut = maximumScarpEdge;
}
