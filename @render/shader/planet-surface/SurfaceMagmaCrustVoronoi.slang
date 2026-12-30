// Integer-hash-exact GPU port of CPU EvaluateMagmaCrustVoronoi.cpp using double-pre-split lattice origins for
// millimeter-scale spatial alignment between fragment fissures, heightfield geometry, and Jolt collision.
// Includes rank-invariant all-neighbor recessed-rift influence accumulation within a bounded C1 support radius so
// neither primary medial axes nor 3rd/4th-neighbor rank swaps create specular or bevel discontinuities.
// References: Hon et al. (1994); Solomatov (2000); Davies (1996) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceMagmaCrustUint64.slang"
#include "planet-surface/SurfaceMagmaCrustUniforms.slang"
#include "planet-surface/SurfaceMagmaFissureInfluence.slang"

struct GpuMagmaVoronoiPlateHit {
    float edgeDistanceMeters;
    float platePhaseUnit;
    float platePeriodJitter;
    float plateThicknessBias;
    float widthModulation;
    float surfaceRoughness;
    float3 fissureWallDirectionWorldUnit;
    float3 rimNormalPerturbationWorld;
    float3 fissureFluxVectorWorld;
    float fissureTotalSolidAngle;
    float nearRiftEmberProximity;
};

float3 evaluateGpuMagmaVectorNoise3d(int3 anchorCell, float3 anchorFraction, float3 deltaWorldMeters,
                                     float inversePeriod, uint2 seed) {
    const float3 shifted = anchorFraction + deltaWorldMeters * inversePeriod;
    const float3 deltaFloor = floor(shifted);
    const int3 baseCell = anchorCell + int3(deltaFloor);
    const float3 fraction = shifted - deltaFloor;
    const float3 smooth = fraction * fraction * (3.0 - 2.0 * fraction);

    const uint2 factorX = uint2(0x7F4A7C15u, 0x9E3779B9u);
    const uint2 factorY = uint2(0x1CE4E5B9u, 0xBF58476Du);
    const uint2 factorZ = uint2(0x133111EBu, 0x94D049BBu);
    const uint2 termX0 = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.x), factorX);
    const uint2 termX1 = addMagmaUint64(termX0, factorX);
    const uint2 termY0 = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.y), factorY);
    const uint2 termY1 = addMagmaUint64(termY0, factorY);
    const uint2 termZ0 = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.z), factorZ);
    const uint2 termZ1 = addMagmaUint64(termZ0, factorZ);

    const uint2 seedZ0 = seed ^ termZ0;
    const uint2 seedZ1 = seed ^ termZ1;
    const float3 corner000 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ0 ^ termY0 ^ termX0));
    const float3 corner100 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ0 ^ termY0 ^ termX1));
    const float3 corner010 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ0 ^ termY1 ^ termX0));
    const float3 corner110 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ0 ^ termY1 ^ termX1));
    const float3 corner001 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ1 ^ termY0 ^ termX0));
    const float3 corner101 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ1 ^ termY0 ^ termX1));
    const float3 corner011 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ1 ^ termY1 ^ termX0));
    const float3 corner111 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ1 ^ termY1 ^ termX1));

    const float3 blend00 = lerp(corner000, corner100, smooth.x);
    const float3 blend10 = lerp(corner010, corner110, smooth.x);
    const float3 blend01 = lerp(corner001, corner101, smooth.x);
    const float3 blend11 = lerp(corner011, corner111, smooth.x);
    return lerp(lerp(blend00, blend10, smooth.y), lerp(blend01, blend11, smooth.y), smooth.z);
}

GpuMagmaVoronoiPlateHit evaluateGpuMagmaVoronoiPlate3d(float3 deltaWorldMeters, MagmaCrustScaleOriginUniforms scale,
                                                       bool evaluateNearRiftLighting, float riftHalfWidthScaleFactor) {
    const uint2 scaleSeed = scale.scaleSeedLowHighAndReserved.xy;
    const float cellSizeMeters = scale.baseFractionAndCellSizeMeters.w;
    const float3 coarseNoise = evaluateGpuMagmaVectorNoise3d(
        scale.coarseNoiseCellAndReserved.xyz, scale.coarseNoiseFractionAndInversePeriod.xyz, deltaWorldMeters,
        scale.coarseNoiseFractionAndInversePeriod.w, scaleSeed ^ uint2(0xD5E6F701u, 0x11A2B3C4u));
    const float3 fineNoise = evaluateGpuMagmaVectorNoise3d(
        scale.fineNoiseCellAndReserved.xyz, scale.fineNoiseFractionAndInversePeriod.xyz, deltaWorldMeters,
        scale.fineNoiseFractionAndInversePeriod.w, scaleSeed ^ uint2(0x08192A34u, 0x44D5E6F7u));
    const float3 microNoise = evaluateGpuMagmaVectorNoise3d(
        scale.microNoiseCellAndReserved.xyz, scale.microNoiseFractionAndInversePeriod.xyz, deltaWorldMeters,
        scale.microNoiseFractionAndInversePeriod.w, scaleSeed ^ uint2(0x1B2C3D45u, 0x77E8F90Au));

    const float3 shiftedBase =
        scale.baseFractionAndCellSizeMeters.xyz + deltaWorldMeters / cellSizeMeters +
        0.16 * coarseNoise + 0.055 * fineNoise + 0.018 * microNoise;
    const float3 baseDeltaFloor = floor(shiftedBase);
    const int3 baseCell = scale.baseCellAndReserved.xyz + int3(baseDeltaFloor);
    const float3 localPosition = shiftedBase - baseDeltaFloor;

    const uint2 factorX = uint2(0x7F4A7C15u, 0x9E3779B9u);
    const uint2 factorY = uint2(0x1CE4E5B9u, 0xBF58476Du);
    const uint2 factorZ = uint2(0x133111EBu, 0x94D049BBu);
    const uint2 baseTermX = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.x), factorX);
    const uint2 baseTermY = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.y), factorY);
    const uint2 baseTermZ = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.z), factorZ);
    const uint2 termsX[3] = {subtractMagmaUint64(baseTermX, factorX), baseTermX, addMagmaUint64(baseTermX, factorX)};
    const uint2 termsY[3] = {subtractMagmaUint64(baseTermY, factorY), baseTermY, addMagmaUint64(baseTermY, factorY)};
    const uint2 termsZ[3] = {subtractMagmaUint64(baseTermZ, factorZ), baseTermZ, addMagmaUint64(baseTermZ, factorZ)};

    const float axisMinimumSquaredX[3] = {
        (localPosition.x + 0.10) * (localPosition.x + 0.10), 0.0, (1.10 - localPosition.x) * (1.10 - localPosition.x)};
    const float axisMinimumSquaredY[3] = {
        (localPosition.y + 0.10) * (localPosition.y + 0.10), 0.0, (1.10 - localPosition.y) * (1.10 - localPosition.y)};
    const float axisMinimumSquaredZ[3] = {
        (localPosition.z + 0.10) * (localPosition.z + 0.10), 0.0, (1.10 - localPosition.z) * (1.10 - localPosition.z)};

    float bestDistanceSquared = 1.0e18, secondDistanceSquared = 1.0e18;
    float3 bestOffset = float3(0.0, 0.0, 0.0), secondOffset = float3(1.0, 0.0, 0.0);
    int3 bestCellIndices = int3(1, 1, 1);
    int3 secondCellIndices = int3(1, 1, 1);
    uint2 bestCellHash = uint2(0u, 0u);

    const int nearIndexX = localPosition.x < 0.5 ? 0 : 2;
    const int nearIndexY = localPosition.y < 0.5 ? 0 : 2;
    const int nearIndexZ = localPosition.z < 0.5 ? 0 : 2;
    const int3 initialProbes[4] = {
        int3(1, 1, 1), int3(nearIndexX, 1, 1), int3(1, nearIndexY, 1), int3(1, 1, nearIndexZ)};
    [unroll]
    for (int probeIndex = 0; probeIndex < 4; ++probeIndex) {
        const int3 index = initialProbes[probeIndex];
        const uint2 cellHash = advanceMagmaSplitMix64(scaleSeed ^ termsX[index.x] ^ termsY[index.y] ^ termsZ[index.z]);
        const float3 offset = float3(index - 1) + (0.5 + 0.40 * magmaHashToSignedTriple(cellHash)) - localPosition;
        const float distanceSquared = dot(offset, offset);
        if (distanceSquared < bestDistanceSquared) {
            secondDistanceSquared = bestDistanceSquared; secondOffset = bestOffset; secondCellIndices = bestCellIndices;
            bestDistanceSquared = distanceSquared; bestOffset = offset; bestCellHash = cellHash; bestCellIndices = index;
        } else if (distanceSquared < secondDistanceSquared) {
            secondDistanceSquared = distanceSquared; secondOffset = offset; secondCellIndices = index;
        }
    }

    // Pass 1: exact nearest & second-nearest Voronoi sites pruned tightly against secondDistanceSquared.
    for (int indexZ = 0; indexZ < 3; ++indexZ) {
        const float minimumZSquared = axisMinimumSquaredZ[indexZ];
        if (minimumZSquared >= secondDistanceSquared) continue;
        const uint2 seedZ = scaleSeed ^ termsZ[indexZ];
        for (int indexY = 0; indexY < 3; ++indexY) {
            const float minimumYZSquared = minimumZSquared + axisMinimumSquaredY[indexY];
            if (minimumYZSquared >= secondDistanceSquared) continue;
            const uint2 seedYZ = seedZ ^ termsY[indexY];
            for (int indexX = 0; indexX < 3; ++indexX) {
                if ((indexX == 1 && indexY == 1 && indexZ == 1) ||
                    (indexX == nearIndexX && indexY == 1 && indexZ == 1) ||
                    (indexX == 1 && indexY == nearIndexY && indexZ == 1) ||
                    (indexX == 1 && indexY == 1 && indexZ == nearIndexZ)) {
                    continue;
                }
                if (minimumYZSquared + axisMinimumSquaredX[indexX] >= secondDistanceSquared) continue;
                const uint2 cellHash = advanceMagmaSplitMix64(seedYZ ^ termsX[indexX]);
                const float3 offset =
                    float3(float(indexX - 1), float(indexY - 1), float(indexZ - 1)) +
                    (0.5 + 0.40 * magmaHashToSignedTriple(cellHash)) - localPosition;
                const float distanceSquared = dot(offset, offset);
                if (distanceSquared < bestDistanceSquared) {
                    secondDistanceSquared = bestDistanceSquared; secondOffset = bestOffset;
                    secondCellIndices = bestCellIndices;
                    bestDistanceSquared = distanceSquared; bestOffset = offset; bestCellHash = cellHash;
                    bestCellIndices = int3(indexX, indexY, indexZ);
                } else if (distanceSquared < secondDistanceSquared) {
                    secondDistanceSquared = distanceSquared; secondOffset = offset;
                    secondCellIndices = int3(indexX, indexY, indexZ);
                }
            }
        }
    }

    const float3 separation = secondOffset - bestOffset;
    const float separationLength = length(separation);
    const float3 wallDirectionWorldUnit =
        separationLength > 1.0e-6 ? (separation / separationLength) : float3(1.0, 0.0, 0.0);
    const float normalizedEdge =
        separationLength > 1.0e-6 ? dot(0.5 * (bestOffset + secondOffset), wallDirectionWorldUnit) : 0.0;
    const float widthModulation = clamp(1.0 + 0.34 * fineNoise.x + 0.16 * microNoise.y, 0.55, 1.48);
    const float riftHalfWidthMeters = riftHalfWidthScaleFactor * widthModulation;

    // Pass 2 (close range on Scales 0..1 only): rank-invariant accumulation over ALL 3x3x3 Voronoi walls whose
    // exact bisector plane lies within the 2.20 m C1 support radius (eliminating B<->C and C<->D rank-swap snaps).
    float3 rimPerturbationWorld = float3(0.0, 0.0, 0.0);
    float3 fissureFluxWorld = float3(0.0, 0.0, 0.0);
    float fissureTotalSolidAngle = 0.0;
    float nearRiftEmberProximity = 0.0;
    if (evaluateNearRiftLighting) {
        const float maximumSupportedEdgeMeters = riftHalfWidthMeters + 2.25;
        const float maximumNeighborDistance =
            sqrt(bestDistanceSquared) + 2.0 * (maximumSupportedEdgeMeters / max(cellSizeMeters, 0.25));
        const float maximumNeighborDistanceSquared = maximumNeighborDistance * maximumNeighborDistance;
        // Exact mathematical early-out: if the closest non-best site exceeds maximumNeighborDistance, NO site can!
        if (secondDistanceSquared < maximumNeighborDistanceSquared) {
            if (separationLength > 1.0e-6) {
                accumulateVoronoiFissureWallInfluence(
                    max(0.0, normalizedEdge) * cellSizeMeters, riftHalfWidthMeters, wallDirectionWorldUnit,
                    rimPerturbationWorld, fissureFluxWorld, fissureTotalSolidAngle, nearRiftEmberProximity);
            }
            for (int indexZ = 0; indexZ < 3; ++indexZ) {
                const float minimumZSquared = axisMinimumSquaredZ[indexZ];
                if (minimumZSquared >= maximumNeighborDistanceSquared) continue;
                const uint2 seedZ = scaleSeed ^ termsZ[indexZ];
                for (int indexY = 0; indexY < 3; ++indexY) {
                    const float minimumYZSquared = minimumZSquared + axisMinimumSquaredY[indexY];
                    if (minimumYZSquared >= maximumNeighborDistanceSquared) continue;
                    const uint2 seedYZ = seedZ ^ termsY[indexY];
                    for (int indexX = 0; indexX < 3; ++indexX) {
                        if ((indexX == bestCellIndices.x && indexY == bestCellIndices.y && indexZ == bestCellIndices.z) ||
                            (indexX == secondCellIndices.x && indexY == secondCellIndices.y &&
                             indexZ == secondCellIndices.z)) {
                            continue;
                        }
                        if (minimumYZSquared + axisMinimumSquaredX[indexX] >= maximumNeighborDistanceSquared) continue;
                        const uint2 cellHash = advanceMagmaSplitMix64(seedYZ ^ termsX[indexX]);
                        const float3 offset =
                            float3(float(indexX - 1), float(indexY - 1), float(indexZ - 1)) +
                            (0.5 + 0.40 * magmaHashToSignedTriple(cellHash)) - localPosition;
                        if (dot(offset, offset) >= maximumNeighborDistanceSquared) continue;
                        const float3 neighborSeparation = offset - bestOffset;
                        const float neighborSeparationLength = length(neighborSeparation);
                        if (neighborSeparationLength > 1.0e-6) {
                            const float3 neighborWallDirection = neighborSeparation / neighborSeparationLength;
                            const float neighborEdgeMeters =
                                max(0.0, dot(0.5 * (bestOffset + offset), neighborWallDirection)) * cellSizeMeters;
                            accumulateVoronoiFissureWallInfluence(
                                neighborEdgeMeters, riftHalfWidthMeters, neighborWallDirection, rimPerturbationWorld,
                                fissureFluxWorld, fissureTotalSolidAngle, nearRiftEmberProximity);
                        }
                    }
                }
            }
        }
    }

    const uint2 phaseHash = advanceMagmaSplitMix64(bestCellHash ^ uint2(0x963EE407u, 0xA24BAED4u));
    const uint2 periodHash = advanceMagmaSplitMix64(phaseHash);
    const uint2 thicknessHash = advanceMagmaSplitMix64(periodHash);

    GpuMagmaVoronoiPlateHit hit;
    hit.edgeDistanceMeters = max(0.0, normalizedEdge) * cellSizeMeters;
    hit.platePhaseUnit = magmaHashToUnitFloat(phaseHash);
    hit.platePeriodJitter = 0.78 + 0.44 * magmaHashToUnitFloat(periodHash);
    hit.plateThicknessBias = 2.0 * magmaHashToUnitFloat(thicknessHash) - 1.0;
    hit.widthModulation = widthModulation;
    hit.surfaceRoughness = 0.6 * fineNoise.z + 0.4 * microNoise.z;
    hit.fissureWallDirectionWorldUnit = wallDirectionWorldUnit;
    hit.rimNormalPerturbationWorld = rimPerturbationWorld;
    hit.fissureFluxVectorWorld = fissureFluxWorld;
    hit.fissureTotalSolidAngle = fissureTotalSolidAngle;
    hit.nearRiftEmberProximity = nearRiftEmberProximity;
    return hit;
}
