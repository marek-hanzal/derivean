#pragma once

#include "simulation/surface/mesh/SurfaceMeshColumnGeometry.slang"
#include "simulation/surface/mesh/SurfaceMeshNeighborhood.slang"
#include "simulation/surface/mesh/SurfaceMeshSampling.slang"

SurfaceMeshColumnGeometry reconstructSurfaceMeshColumn(
    SurfaceMeshNeighborhood neighborhood, float4 columnBounds, float cellSpacingMeters, float planetRadiusMeters
) {
    const float minimumEastMeters = columnBounds.x;
    const float maximumEastMeters = columnBounds.z;
    const float minimumNorthMeters = -columnBounds.w;
    const float maximumNorthMeters = -columnBounds.y;

    // Treat slopes up to ~63 deg as continuous connected mountain terrain; only true sheer cliffs (>2*dx
    // and >2 m) disconnect corners and emit vertical cliff walls (#88, #108).
    const float cliffThresholdMeters = computeSurfaceCliffThresholdMeters(cellSpacingMeters);

    float continuousHeightSouthWest, continuousTemperatureSouthWest; float3 continuousNormalSouthWest;
    float continuousHeightSouthEast, continuousTemperatureSouthEast; float3 continuousNormalSouthEast;
    float continuousHeightNorthEast, continuousTemperatureNorthEast; float3 continuousNormalNorthEast;
    float continuousHeightNorthWest, continuousTemperatureNorthWest; float3 continuousNormalNorthWest;
    evaluateSharedCorner(neighborhood.southWest, neighborhood.south, neighborhood.west, neighborhood.center, neighborhood.center.continuousCurvedHeight, neighborhood.center.temperatureKelvin,
                         cellSpacingMeters, minimumEastMeters, minimumNorthMeters, planetRadiusMeters, cliffThresholdMeters,
                         continuousHeightSouthWest, continuousTemperatureSouthWest, continuousNormalSouthWest);
    evaluateSharedCorner(neighborhood.south, neighborhood.southEast, neighborhood.center, neighborhood.east, neighborhood.center.continuousCurvedHeight, neighborhood.center.temperatureKelvin,
                         cellSpacingMeters, maximumEastMeters, minimumNorthMeters, planetRadiusMeters, cliffThresholdMeters,
                         continuousHeightSouthEast, continuousTemperatureSouthEast, continuousNormalSouthEast);
    evaluateSharedCorner(neighborhood.center, neighborhood.east, neighborhood.north, neighborhood.northEast, neighborhood.center.continuousCurvedHeight, neighborhood.center.temperatureKelvin,
                         cellSpacingMeters, maximumEastMeters, maximumNorthMeters, planetRadiusMeters, cliffThresholdMeters,
                         continuousHeightNorthEast, continuousTemperatureNorthEast, continuousNormalNorthEast);
    evaluateSharedCorner(neighborhood.west, neighborhood.center, neighborhood.northWest, neighborhood.north, neighborhood.center.continuousCurvedHeight, neighborhood.center.temperatureKelvin,
                         cellSpacingMeters, minimumEastMeters, maximumNorthMeters, planetRadiusMeters, cliffThresholdMeters,
                         continuousHeightNorthWest, continuousTemperatureNorthWest, continuousNormalNorthWest);

    // Track whether any 2x2 corner on an edge hit the sheer-cliff threshold so disconnected cliff edges
    // ALWAYS emit a sealing vertical wall (eliminating any crack between 2x2 corner test and 1D edge test).
    const bool southWestCliff = (max(max(neighborhood.southWest.rawElevationOffset, neighborhood.south.rawElevationOffset), max(neighborhood.west.rawElevationOffset, neighborhood.center.rawElevationOffset)) -
                          min(min(neighborhood.southWest.rawElevationOffset, neighborhood.south.rawElevationOffset), min(neighborhood.west.rawElevationOffset, neighborhood.center.rawElevationOffset))) > cliffThresholdMeters;
    const bool southEastCliff = (max(max(neighborhood.south.rawElevationOffset, neighborhood.southEast.rawElevationOffset), max(neighborhood.center.rawElevationOffset, neighborhood.east.rawElevationOffset)) -
                          min(min(neighborhood.south.rawElevationOffset, neighborhood.southEast.rawElevationOffset), min(neighborhood.center.rawElevationOffset, neighborhood.east.rawElevationOffset))) > cliffThresholdMeters;
    const bool northEastCliff = (max(max(neighborhood.center.rawElevationOffset, neighborhood.east.rawElevationOffset), max(neighborhood.north.rawElevationOffset, neighborhood.northEast.rawElevationOffset)) -
                          min(min(neighborhood.center.rawElevationOffset, neighborhood.east.rawElevationOffset), min(neighborhood.north.rawElevationOffset, neighborhood.northEast.rawElevationOffset))) > cliffThresholdMeters;
    const bool northWestCliff = (max(max(neighborhood.west.rawElevationOffset, neighborhood.center.rawElevationOffset), max(neighborhood.northWest.rawElevationOffset, neighborhood.north.rawElevationOffset)) -
                          min(min(neighborhood.west.rawElevationOffset, neighborhood.center.rawElevationOffset), min(neighborhood.northWest.rawElevationOffset, neighborhood.north.rawElevationOffset))) > cliffThresholdMeters;

    float cornerHeightSouthWest = continuousHeightSouthWest;
    float cornerHeightSouthEast = continuousHeightSouthEast;
    float cornerHeightNorthEast = continuousHeightNorthEast;
    float cornerHeightNorthWest = continuousHeightNorthWest;
    float cornerTemperatureSouthWest = continuousTemperatureSouthWest;
    float cornerTemperatureSouthEast = continuousTemperatureSouthEast;
    float cornerTemperatureNorthEast = continuousTemperatureNorthEast;
    float cornerTemperatureNorthWest = continuousTemperatureNorthWest;
    float3 cornerNormalSouthWest = continuousNormalSouthWest;
    float3 cornerNormalSouthEast = continuousNormalSouthEast;
    float3 cornerNormalNorthEast = continuousNormalNorthEast;
    float3 cornerNormalNorthWest = continuousNormalNorthWest;
    float smoothFactor = 1.0;

    const bool touchesRigidBlocks = neighborhood.center.usesRigidBlocks || neighborhood.east.usesRigidBlocks || neighborhood.west.usesRigidBlocks ||
        neighborhood.north.usesRigidBlocks || neighborhood.south.usesRigidBlocks;
    float morphWeightSouthWest = 1.0;
    float morphWeightSouthEast = 1.0;
    float morphWeightNorthEast = 1.0;
    float morphWeightNorthWest = 1.0;
    if (touchesRigidBlocks) {
        morphWeightSouthWest = computeDomain0SmoothMorph(minimumEastMeters, minimumNorthMeters);
        morphWeightSouthEast = computeDomain0SmoothMorph(maximumEastMeters, minimumNorthMeters);
        morphWeightNorthEast = computeDomain0SmoothMorph(maximumEastMeters, maximumNorthMeters);
        morphWeightNorthWest = computeDomain0SmoothMorph(minimumEastMeters, maximumNorthMeters);
    }

    if (neighborhood.center.usesRigidBlocks) {
        smoothFactor = 0.25 * (morphWeightSouthWest + morphWeightSouthEast + morphWeightNorthEast + morphWeightNorthWest);

        cornerHeightSouthWest = lerp(neighborhood.center.quantizedCurvedHeight, continuousHeightSouthWest, morphWeightSouthWest);
        cornerHeightSouthEast = lerp(neighborhood.center.quantizedCurvedHeight, continuousHeightSouthEast, morphWeightSouthEast);
        cornerHeightNorthEast = lerp(neighborhood.center.quantizedCurvedHeight, continuousHeightNorthEast, morphWeightNorthEast);
        cornerHeightNorthWest = lerp(neighborhood.center.quantizedCurvedHeight, continuousHeightNorthWest, morphWeightNorthWest);
        cornerTemperatureSouthWest = lerp(neighborhood.center.temperatureKelvin, continuousTemperatureSouthWest, morphWeightSouthWest);
        cornerTemperatureSouthEast = lerp(neighborhood.center.temperatureKelvin, continuousTemperatureSouthEast, morphWeightSouthEast);
        cornerTemperatureNorthEast = lerp(neighborhood.center.temperatureKelvin, continuousTemperatureNorthEast, morphWeightNorthEast);
        cornerTemperatureNorthWest = lerp(neighborhood.center.temperatureKelvin, continuousTemperatureNorthWest, morphWeightNorthWest);

        const float3 upNormal = float3(0.0, 1.0, 0.0);
        cornerNormalSouthWest = normalize(lerp(upNormal, continuousNormalSouthWest, lerp(0.35, 1.0, morphWeightSouthWest)));
        cornerNormalSouthEast = normalize(lerp(upNormal, continuousNormalSouthEast, lerp(0.35, 1.0, morphWeightSouthEast)));
        cornerNormalNorthEast = normalize(lerp(upNormal, continuousNormalNorthEast, lerp(0.35, 1.0, morphWeightNorthEast)));
        cornerNormalNorthWest = normalize(lerp(upNormal, continuousNormalNorthWest, lerp(0.35, 1.0, morphWeightNorthWest)));
    }
    SurfaceMeshColumnGeometry geometry;
    geometry.heights = float4(cornerHeightSouthWest, cornerHeightSouthEast, cornerHeightNorthEast, cornerHeightNorthWest);
    geometry.temperatures = float4(cornerTemperatureSouthWest, cornerTemperatureSouthEast, cornerTemperatureNorthEast, cornerTemperatureNorthWest);
    geometry.continuousHeights = float4(continuousHeightSouthWest, continuousHeightSouthEast, continuousHeightNorthEast, continuousHeightNorthWest);
    geometry.morphWeights = float4(morphWeightSouthWest, morphWeightSouthEast, morphWeightNorthEast, morphWeightNorthWest);
    geometry.cliffs = bool4(southWestCliff, southEastCliff, northEastCliff, northWestCliff);
    geometry.southWestNormal = cornerNormalSouthWest;
    geometry.southEastNormal = cornerNormalSouthEast;
    geometry.northEastNormal = cornerNormalNorthEast;
    geometry.northWestNormal = cornerNormalNorthWest;
    geometry.smoothFactor = smoothFactor;
    geometry.touchesRigidBlocks = touchesRigidBlocks;
    return geometry;
}
