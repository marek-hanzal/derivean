#pragma once

#include "simulation/surface/mesh/SurfaceMeshColumnGeometry.slang"
#include "simulation/surface/mesh/SurfaceMeshNeighborhood.slang"
#include "simulation/surface/mesh/SurfaceMeshWallSampling.slang"

// Side vectors are ordered east, west, north, south.
struct SurfaceMeshWallNeighbors {
    float4 minimumHeights;
    bool4 sharpCliffs;
    bool4 mixedEdges;
    float seamSkirtMargin;
};

SurfaceMeshWallNeighbors findSurfaceMeshWallNeighbors(
    SurfaceMeshNeighborhood neighborhood, SurfaceMeshColumnGeometry geometry, uint domainIndex, uint2 cell,
    float4 columnBounds, float cellSpacingMeters, float cellMinTopHeight, float sealDropMeters, float planetRadiusMeters
) {
    const float minimumEastMeters = columnBounds.x;
    const float maximumEastMeters = columnBounds.z;
    const float minimumNorthMeters = -columnBounds.w;
    const float maximumNorthMeters = -columnBounds.y;
    const bool isVoxelDomain = (domainIndex == 0u);

    const float centerEastMeters = minimumEastMeters + 0.5 * cellSpacingMeters;
    const float centerNorthMeters = minimumNorthMeters + 0.5 * cellSpacingMeters;

    const float morphSkirtPad = (geometry.touchesRigidBlocks && (geometry.morphWeights.x + geometry.morphWeights.y + geometry.morphWeights.z + geometry.morphWeights.w) > 0.004) ? 0.08 : 0.0;
    float eastNeighborHeight = (cell.x + 1u < kDomainDimension)
        ? (isVoxelDomain ? (min(neighborhood.east.quantizedCurvedHeight, min(geometry.heights.y, geometry.heights.z)) - morphSkirtPad) : neighborhood.east.continuousCurvedHeight)
        : (cellMinTopHeight - sealDropMeters);
    float westNeighborHeight = (cell.x > 0u)
        ? (isVoxelDomain ? (min(neighborhood.west.quantizedCurvedHeight, min(geometry.heights.x, geometry.heights.w)) - morphSkirtPad) : neighborhood.west.continuousCurvedHeight)
        : (cellMinTopHeight - sealDropMeters);
    float northNeighborHeight = (cell.y + 1u < kDomainDimension)
        ? (isVoxelDomain ? (min(neighborhood.north.quantizedCurvedHeight, min(geometry.heights.z, geometry.heights.w)) - morphSkirtPad) : neighborhood.north.continuousCurvedHeight)
        : (cellMinTopHeight - sealDropMeters);
    float southNeighborHeight = (cell.y > 0u)
        ? (isVoxelDomain ? (min(neighborhood.south.quantizedCurvedHeight, min(geometry.heights.x, geometry.heights.y)) - morphSkirtPad) : neighborhood.south.continuousCurvedHeight)
        : (cellMinTopHeight - sealDropMeters);

    // Keep risers where a rigid block meets an adjoining surface before the common morph completes.
    // Shared corners on continuous media need walls only at sheer cliffs and domain rims.
    bool eastIsSharpCliff = (cell.x + 1u == kDomainDimension) ||
                            ((neighborhood.center.usesRigidBlocks || neighborhood.east.usesRigidBlocks) && min(geometry.morphWeights.y, geometry.morphWeights.z) < 0.999) ||
                            geometry.cliffs.y || geometry.cliffs.z;
    bool westIsSharpCliff = (cell.x == 0u) ||
                            ((neighborhood.center.usesRigidBlocks || neighborhood.west.usesRigidBlocks) && min(geometry.morphWeights.x, geometry.morphWeights.w) < 0.999) ||
                            geometry.cliffs.x || geometry.cliffs.w;
    bool northIsSharpCliff = (cell.y + 1u == kDomainDimension) ||
                             ((neighborhood.center.usesRigidBlocks || neighborhood.north.usesRigidBlocks) && min(geometry.morphWeights.w, geometry.morphWeights.z) < 0.999) ||
                             geometry.cliffs.z || geometry.cliffs.w;
    bool southIsSharpCliff = (cell.y == 0u) ||
                             ((neighborhood.center.usesRigidBlocks || neighborhood.south.usesRigidBlocks) && min(geometry.morphWeights.x, geometry.morphWeights.y) < 0.999) ||
                             geometry.cliffs.x || geometry.cliffs.y;

    // Ensure outer rims of finer domains and coarse seam skirts extend cleanly past sloped neighbors
    // even across steep mountain terrain (#88, #108).
    const float seamSkirtMargin = max(0.75, 0.50 * cellSpacingMeters);
    if (domainIndex < 3u) {
        const uint coarseDomain = domainIndex + 1u;
        if (cell.x + 1u == kDomainDimension) {
            eastNeighborHeight = min(
                min(eastNeighborHeight, cellMinTopHeight),
                sampleCoarseOuterNeighborHeight(coarseDomain, maximumEastMeters + 0.5 * cellSpacingMeters, centerNorthMeters, planetRadiusMeters)
            ) - seamSkirtMargin;
        }
        if (cell.x == 0u) {
            westNeighborHeight = min(
                min(westNeighborHeight, cellMinTopHeight),
                sampleCoarseOuterNeighborHeight(coarseDomain, minimumEastMeters - 0.5 * cellSpacingMeters, centerNorthMeters, planetRadiusMeters)
            ) - seamSkirtMargin;
        }
        if (cell.y + 1u == kDomainDimension) {
            northNeighborHeight = min(
                min(northNeighborHeight, cellMinTopHeight),
                sampleCoarseOuterNeighborHeight(coarseDomain, centerEastMeters, maximumNorthMeters + 0.5 * cellSpacingMeters, planetRadiusMeters)
            ) - seamSkirtMargin;
        }
        if (cell.y == 0u) {
            southNeighborHeight = min(
                min(southNeighborHeight, cellMinTopHeight),
                sampleCoarseOuterNeighborHeight(coarseDomain, centerEastMeters, minimumNorthMeters - 0.5 * cellSpacingMeters, planetRadiusMeters)
            ) - seamSkirtMargin;
        }
    }

    SurfaceMeshWallNeighbors neighbors;
    neighbors.minimumHeights = float4(eastNeighborHeight, westNeighborHeight, northNeighborHeight, southNeighborHeight);
    neighbors.sharpCliffs = bool4(eastIsSharpCliff, westIsSharpCliff, northIsSharpCliff, southIsSharpCliff);
    neighbors.mixedEdges = bool4(
        cell.x + 1u < kDomainDimension && (neighborhood.center.usesRigidBlocks != neighborhood.east.usesRigidBlocks),
        cell.x > 0u && (neighborhood.center.usesRigidBlocks != neighborhood.west.usesRigidBlocks),
        cell.y + 1u < kDomainDimension && (neighborhood.center.usesRigidBlocks != neighborhood.north.usesRigidBlocks),
        cell.y > 0u && (neighborhood.center.usesRigidBlocks != neighborhood.south.usesRigidBlocks)
    );
    neighbors.seamSkirtMargin = seamSkirtMargin;
    return neighbors;
}
