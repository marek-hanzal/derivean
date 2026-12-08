SurfaceCellState sampleProbeCrosshairColumn(
    uint domainIndex, SurfaceHeightPatch patch, float2 fraction, SurfaceCellState owningCell
) {
    if (!patch.interpolatesCellCenters) {
        return owningCell;
    }

    const uint2 minimumCell = uint2(patch.minimumCell);
    const uint2 maximumCell = min(minimumCell + 1u, 511u);
    const SurfaceCellState corners[4] = {
        readSurfaceProbeCell(domainIndex, minimumCell),
        readSurfaceProbeCell(domainIndex, uint2(maximumCell.x, minimumCell.y)),
        readSurfaceProbeCell(domainIndex, uint2(minimumCell.x, maximumCell.y)),
        readSurfaceProbeCell(domainIndex, maximumCell)
    };
    const float4 cornerDepths = float4(
        corners[0].depthMomentumTemperature.x, corners[1].depthMomentumTemperature.x,
        corners[2].depthMomentumTemperature.x, corners[3].depthMomentumTemperature.x
    );
    const float4 cornerWeights = float4(1.0 - fraction.x, fraction.x, 1.0 - fraction.x, fraction.x) *
        float4(1.0 - fraction.y, 1.0 - fraction.y, fraction.y, fraction.y);
    const float4 depthContributions = max(cornerDepths, 0.0) * cornerWeights;
    uint strongestCorner = 0u;
    [unroll]
    for (uint cornerIndex = 1u; cornerIndex < 4u; ++cornerIndex) {
        if (depthContributions[cornerIndex] > depthContributions[strongestCorner]) {
            strongestCorner = cornerIndex;
        }
    }

    // The strongest contributor to stored depth supplies a single real material and its
    // thermal state. Equal contributions follow patch order. A dry patch keeps the hit cell.
    // Keeping phase, temperature, and parent together also keeps the viscosity law coherent.
    SurfaceCellState sampledCell = owningCell;
    if (depthContributions[strongestCorner] > 0.0) {
        const SurfaceCellState representative = corners[strongestCorner];
        sampledCell.depthMomentumTemperature.w = representative.depthMomentumTemperature.w;
        sampledCell.enthalpyAndRates.zw = representative.enthalpyAndRates.zw;
        sampledCell.substrateAndMaterial.y = representative.substrateAndMaterial.y;
        sampledCell.precisionAndThermodynamics.z = representative.precisionAndThermodynamics.z;
    }

    // Keep geometric depth and momentum on the same bilinear patch for velocity recovery.
    sampledCell.depthMomentumTemperature.xyz = lerp(
        lerp(corners[0].depthMomentumTemperature.xyz, corners[1].depthMomentumTemperature.xyz, fraction.x),
        lerp(corners[2].depthMomentumTemperature.xyz, corners[3].depthMomentumTemperature.xyz, fraction.x),
        fraction.y
    );
    sampledCell.substrateAndMaterial.x = interpolateSurfaceProbePatch(float4(
        corners[0].substrateAndMaterial.x, corners[1].substrateAndMaterial.x,
        corners[2].substrateAndMaterial.x, corners[3].substrateAndMaterial.x
    ), fraction);
    sampledCell.enthalpyAndRates.y = interpolateSurfaceProbePatch(patch.cornerRatesMetersPerSecond, fraction);
    return sampledCell;
}
