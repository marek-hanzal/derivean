#pragma once

#include "simulation/SurfaceThermalDepth.slang"

float computeLocalSurfaceColumnElevationMeters(
    uint domainIndex,
    float bedrockElevationMeters,
    float fluidDepthMeters,
    float referenceDepthMeters,
    float thermalColumnDepthMeters,
    float planetReferenceDepthMeters
) {
    // Preserve D0's existing voxel elevation convention. The continuous domains use the
    // stored height of a dry column or thin film for both geometry and probe sampling.
    const float minimumGeometricDepthMeters = domainIndex == 0u ? 1.0e-3 : 0.0;
    const float planetaryFluidOffsetMeters = computePlanetaryFluidElevationOffsetMeters(
        thermalColumnDepthMeters, planetReferenceDepthMeters
    );
    return bedrockElevationMeters + planetaryFluidOffsetMeters +
        (max(fluidDepthMeters, minimumGeometricDepthMeters) - referenceDepthMeters);
}

// The D3 collar and the 1:1 horizon use the same geometric height of the live planet.
float computePlanetarySurfaceColumnElevationMeters(
    float bedrockElevationMeters,
    float fluidDepthMeters,
    float referenceDepthMeters
) {
    return bedrockElevationMeters + max(fluidDepthMeters, 0.0) - referenceDepthMeters;
}
