#pragma once

void writeDomainZeroLiquidContactPatch(
    uint eastThread,
    uint northThread,
    float2 probeCenterMeters,
    float spacingMeters,
    int2 firstDomainColumn,
    float2 firstColumnMinimumMeters
) {
    if (eastThread == 0u && northThread == 0u) {
        storeProbeFloat4(kLiquidContactPatchDescriptorOffsetBytes,
                         float4(firstColumnMinimumMeters - probeCenterMeters, 1.0, 0.0));
    }

    const uint firstEastOffset = eastThread * 8u;
    const uint firstNorthOffset = northThread * 2u;
    for (uint northOffset = firstNorthOffset; northOffset < firstNorthOffset + 2u; ++northOffset) {
        for (uint eastOffset = firstEastOffset; eastOffset < firstEastOffset + 8u; ++eastOffset) {
            const int2 domainColumn = firstDomainColumn + int2(eastOffset, northOffset);
            float2 liquidColumn = float2(0.0, -1.0);
            if (all(domainColumn >= int2(0)) && all(domainColumn < int2(kDomainDimension))) {
                const SurfaceCellState cellState = surfaceStates[uint(domainColumn.y) * kDomainDimension + uint(domainColumn.x)];
                const float2 columnCenterMeters = firstColumnMinimumMeters +
                    (float2(eastOffset, northOffset) + 0.5) * spacingMeters;
                liquidColumn = float2(
                    computeDomainZeroSurfaceElevationOffsetMeters(cellState) -
                        computeCurvatureDropMeters(columnCenterMeters.x, columnCenterMeters.y, uniforms.rayOriginMeters.w),
                    computeProbeLiquidDepthMeters(cellState)
                );
            }
            const uint columnIndex = northOffset * kLiquidContactPatchDimension + eastOffset;
            probeOutput.Store2(kLiquidContactPatchOffsetBytes + columnIndex * kLiquidColumnByteStride, asuint(liquidColumn));
        }
    }
}

// Dispatched as (1, 4, 1) with [numthreads(8, 8, 1)] = 8x32 = 256 threads:
// - All 256 threads populate fine (+/-2.0 m, 0.125 m) and coarse (+/-16.0 m, 1.0 m exact max-pooled)
//   solid-obstacle and free-surface wave height patches in a single shared cell-read pass (#110, #127).
// - The first workgroup shares crosshair traversal. Thread (0, 0) writes the hit and capsule header.
