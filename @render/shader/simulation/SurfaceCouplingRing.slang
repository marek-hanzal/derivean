// Both the halo momentum budget and reflux visit these fully exposed coarse cells.
uint countExteriorRingCells(uint minimumEast, uint maximumEast, uint minimumNorth, uint maximumNorth) {
    return 2u * ((maximumEast - minimumEast + 1u) + (maximumNorth - minimumNorth - 1u));
}

float computeWetColumnDepthMeters(float fluidDepthMeters) {
    return (fluidDepthMeters > kDryDepthThresholdMeters) ? fluidDepthMeters : 0.0;
}

// The ring surrounds the shifted fine footprint. Every reflux cell has 100% exposed composite area.
uint2 resolveExteriorRingCoordinates(uint ringIndex, uint minimumEast, uint maximumEast, uint minimumNorth, uint maximumNorth) {
    const uint width = maximumEast - minimumEast + 1u;
    const uint innerHeight = maximumNorth - minimumNorth - 1u;
    if (ringIndex < width) {
        return uint2(minimumEast + ringIndex, minimumNorth);
    }
    if (ringIndex < 2u * width) {
        return uint2(minimumEast + (ringIndex - width), maximumNorth);
    }
    if (ringIndex < 2u * width + innerHeight) {
        return uint2(minimumEast, minimumNorth + 1u + (ringIndex - 2u * width));
    }
    return uint2(maximumEast, minimumNorth + 1u + (ringIndex - 2u * width - innerHeight));
}
