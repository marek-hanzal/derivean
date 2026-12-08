#pragma once

#include "simulation/surface/mesh/SurfaceMeshNeighborhood.slang"
#include "simulation/surface/mesh/SurfaceMeshSampling.slang"

SurfaceMeshNeighborhood readSurfaceMeshNeighborhood(
    uint domainIndex, uint2 cell, float cellSpacingMeters, float referenceDepthMeters,
    float verticalQuantizationMeters, float planetRadiusMeters
) {
    SurfaceMeshNeighborhood neighborhood;
    // Fetch 3x3 simulated neighborhood around (eastCell, northCell) for exact shared corner heights,
    // temperatures, and Phong-interpolated slope normals (#108).
    const int eastCoordinate = int(cell.x);
    const int northCoordinate = int(cell.y);
    neighborhood.center = sampleColumnPoint(domainIndex, eastCoordinate, northCoordinate, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    neighborhood.east = sampleColumnPoint(domainIndex, eastCoordinate + 1, northCoordinate, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    neighborhood.west = sampleColumnPoint(domainIndex, eastCoordinate - 1, northCoordinate, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    neighborhood.north = sampleColumnPoint(domainIndex, eastCoordinate, northCoordinate + 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    neighborhood.south = sampleColumnPoint(domainIndex, eastCoordinate, northCoordinate - 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    neighborhood.southWest = sampleColumnPoint(domainIndex, eastCoordinate - 1, northCoordinate - 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    neighborhood.southEast = sampleColumnPoint(domainIndex, eastCoordinate + 1, northCoordinate - 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    neighborhood.northWest = sampleColumnPoint(domainIndex, eastCoordinate - 1, northCoordinate + 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    neighborhood.northEast = sampleColumnPoint(domainIndex, eastCoordinate + 1, northCoordinate + 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters);
    return neighborhood;
}
