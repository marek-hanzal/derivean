// Integer-hash-exact GPU port of CPU EvaluateMagmaCrustVoronoi.cpp using double-pre-split lattice origins for
// millimeter-scale spatial alignment between fragment fissures, heightfield geometry, and Jolt collision.
// Includes rank-invariant all-neighbor recessed-rift influence accumulation within a bounded C1 support radius so
// neither primary medial axes nor 3rd/4th-neighbor rank swaps create specular or bevel discontinuities.
// References: Hon et al. (1994); Solomatov (2000); Davies (1996) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceMagmaCrustUniforms.slang"
#include "planet-surface/SurfaceMagmaFissureInfluence.slang"
#include "planet-surface/SurfaceMagmaLatticeCommon.slang"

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
    return evaluateMagmaSplitMixVectorNoiseThreeDimensional(baseCell, fraction, seed);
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

    const MagmaVoronoiLatticeNeighborhood neighborhood =
        buildMagmaVoronoiLatticeNeighborhood(baseCell, localPosition, 0.40);
    const MagmaVoronoiNearestSites sites =
        resolveMagmaVoronoiNearestSites(neighborhood, localPosition, scaleSeed, 0.40);

    const float3 separation = sites.secondOffset - sites.bestOffset;
    const float separationLength = length(separation);
    const float3 wallDirectionWorldUnit =
        separationLength > 1.0e-6 ? (separation / separationLength) : float3(1.0, 0.0, 0.0);
    const float normalizedEdge =
        separationLength > 1.0e-6 ? dot(0.5 * (sites.bestOffset + sites.secondOffset), wallDirectionWorldUnit) : 0.0;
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
            sqrt(sites.bestDistanceSquared) + 2.0 * (maximumSupportedEdgeMeters / max(cellSizeMeters, 0.25));
        const float maximumNeighborDistanceSquared = maximumNeighborDistance * maximumNeighborDistance;
        // Exact mathematical early-out: if the closest non-best site exceeds maximumNeighborDistance, NO site can!
        if (sites.secondDistanceSquared < maximumNeighborDistanceSquared) {
            if (separationLength > 1.0e-6) {
                accumulateVoronoiFissureWallInfluence(
                    max(0.0, normalizedEdge) * cellSizeMeters, riftHalfWidthMeters, wallDirectionWorldUnit,
                    rimPerturbationWorld, fissureFluxWorld, fissureTotalSolidAngle, nearRiftEmberProximity);
            }
            for (int indexZ = 0; indexZ < 3; ++indexZ) {
                const float minimumZSquared = neighborhood.axisMinimumSquaredZ[indexZ];
                if (minimumZSquared >= maximumNeighborDistanceSquared) continue;
                const uint2 seedZ = scaleSeed ^ neighborhood.termsZ[indexZ];
                for (int indexY = 0; indexY < 3; ++indexY) {
                    const float minimumYZSquared = minimumZSquared + neighborhood.axisMinimumSquaredY[indexY];
                    if (minimumYZSquared >= maximumNeighborDistanceSquared) continue;
                    const uint2 seedYZ = seedZ ^ neighborhood.termsY[indexY];
                    for (int indexX = 0; indexX < 3; ++indexX) {
                        if ((indexX == sites.bestCellIndices.x && indexY == sites.bestCellIndices.y &&
                             indexZ == sites.bestCellIndices.z) ||
                            (indexX == sites.secondCellIndices.x && indexY == sites.secondCellIndices.y &&
                             indexZ == sites.secondCellIndices.z)) {
                            continue;
                        }
                        if (minimumYZSquared + neighborhood.axisMinimumSquaredX[indexX] >=
                            maximumNeighborDistanceSquared) {
                            continue;
                        }
                        const uint2 cellHash = advanceMagmaSplitMix64(seedYZ ^ neighborhood.termsX[indexX]);
                        const float3 offset =
                            float3(float(indexX - 1), float(indexY - 1), float(indexZ - 1)) +
                            (0.5 + 0.40 * magmaHashToSignedTriple(cellHash)) - localPosition;
                        if (dot(offset, offset) >= maximumNeighborDistanceSquared) continue;
                        const float3 neighborSeparation = offset - sites.bestOffset;
                        const float neighborSeparationLength = length(neighborSeparation);
                        if (neighborSeparationLength > 1.0e-6) {
                            const float3 neighborWallDirection = neighborSeparation / neighborSeparationLength;
                            const float neighborEdgeMeters =
                                max(0.0, dot(0.5 * (sites.bestOffset + offset), neighborWallDirection)) * cellSizeMeters;
                            accumulateVoronoiFissureWallInfluence(
                                neighborEdgeMeters, riftHalfWidthMeters, neighborWallDirection, rimPerturbationWorld,
                                fissureFluxWorld, fissureTotalSolidAngle, nearRiftEmberProximity);
                        }
                    }
                }
            }
        }
    }

    const uint2 phaseHash = advanceMagmaSplitMix64(sites.bestCellHash ^ uint2(0x963EE407u, 0xA24BAED4u));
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
