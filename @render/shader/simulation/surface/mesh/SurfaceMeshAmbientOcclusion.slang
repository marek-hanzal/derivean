#pragma once

#include "simulation/surface/mesh/SurfaceMeshNeighborhood.slang"

float evaluateSurfaceMeshAmbientOcclusion(
    SurfaceMeshNeighborhood neighborhood, uint2 cell, float cellSpacingMeters, float smoothFactor
) {
    const float raisedNeighborCount =
        ((cell.x + 1u < kDomainDimension && neighborhood.east.quantizedOffset > neighborhood.center.quantizedOffset + 0.002) ? 1.0 : 0.0) +
        ((cell.x > 0u && neighborhood.west.quantizedOffset > neighborhood.center.quantizedOffset + 0.002) ? 1.0 : 0.0) +
        ((cell.y + 1u < kDomainDimension && neighborhood.north.quantizedOffset > neighborhood.center.quantizedOffset + 0.002) ? 1.0 : 0.0) +
        ((cell.y > 0u && neighborhood.south.quantizedOffset > neighborhood.center.quantizedOffset + 0.002) ? 1.0 : 0.0);
    // Apply voxel step ambient occlusion inside D0's crisp voxel core, and transition smoothly into
    // heightfield concavity / valley sky-accessibility AO on Distant Horizons smooth terrain (#108).
    const float voxelAmbientOcclusion = 1.0 - 0.08 * raisedNeighborCount;
    const float neighborMeanElevation = 0.125 * (
        neighborhood.east.rawElevationOffset + neighborhood.west.rawElevationOffset +
        neighborhood.north.rawElevationOffset + neighborhood.south.rawElevationOffset +
        neighborhood.southWest.rawElevationOffset + neighborhood.southEast.rawElevationOffset +
        neighborhood.northWest.rawElevationOffset + neighborhood.northEast.rawElevationOffset
    );
    const float valleyConcavity = max(neighborMeanElevation - neighborhood.center.rawElevationOffset, 0.0) / max(cellSpacingMeters, 0.125);
    const float smoothValleyAmbientOcclusion = clamp(1.0 - valleyConcavity * 0.55, 0.72, 1.0);
    const float topAmbientOcclusion = lerp(voxelAmbientOcclusion, smoothValleyAmbientOcclusion, smoothFactor);
    return topAmbientOcclusion;
}
