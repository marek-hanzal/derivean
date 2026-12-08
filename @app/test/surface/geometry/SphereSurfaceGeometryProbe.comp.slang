#include "simulation/surface/geometry/SphereSurfaceMetric.slang"
#include "simulation/surface/geometry/SphereSurfaceTransport.slang"
#include "simulation/surface/geometry/PlanetDelaunayDualBasis.slang"

struct GeometryProbe {
    GpuSphereSurfaceTile tile;
    GpuSphereSurfaceTile otherTile;
    uint4 bounds;
    uint4 otherCoordinateAndModes;
    float2 radiusMeters;
    uint triangleIndex;
    uint reserved;
    float4 directionHigh;
    float4 directionLow;
};

struct GeometryProbeResult {
    float4 directionHigh;
    float4 directionLow;
    float4 metric;
    float4 secondLengthAndTransport;
    float4 firstTangent;
    float4 secondTangent;
    float4 edgeNormal;
    float4 transportSecondRow;
    uint4 cellIndices;
};

#ifdef DERIVEAN_DXIL
StructuredBuffer<GeometryProbe> probes : register(t0, space0);
StructuredBuffer<GpuPlanetDelaunayTriangleTopology> delaunayTopology : register(t1, space0);
RWStructuredBuffer<GeometryProbeResult> results : register(u0, space1);
#else
StructuredBuffer<GeometryProbe> probes;
StructuredBuffer<GpuPlanetDelaunayTriangleTopology> delaunayTopology;
RWStructuredBuffer<GeometryProbeResult> results;
#endif

[numthreads(32, 1, 1)]
void csMain(uint3 dispatchThread : SV_DispatchThreadID) {
    const uint index = dispatchThread.x;
    const GeometryProbe probe = probes[index];
    GeometryProbeResult result = {};
    const uint mode = probe.otherCoordinateAndModes.z;
    DoubleSingleGeometryVector earthFixedDirection;
    if (mode == 1) {
        earthFixedDirection = {probe.directionHigh.xyz, probe.directionLow.xyz};
    } else {
        const SphereSurfaceFaceFrame face = kSphereSurfaceFaceFrames[probe.tile.cubeFaceIndex];
        const SphereSurfaceProjection minimumBoth = projectSphereSurfaceTile(probe.tile, probe.bounds.xy);
        earthFixedDirection = sphereSurfaceSplitFaceToEarthFixed(face, minimumBoth.direction);
        if (mode == 0) {
            const SphereSurfaceProjection maximumU = projectSphereSurfaceTile(probe.tile, probe.bounds.zy);
            const SphereSurfaceProjection maximumBoth = projectSphereSurfaceTile(probe.tile, probe.bounds.zw);
            const SphereSurfaceProjection maximumV = projectSphereSurfaceTile(probe.tile, probe.bounds.xw);
            const DoubleSingleGeometryVector chordU = sphereSurfaceFaceChord(minimumBoth, maximumU);
            const DoubleSingleGeometryVector chordV = sphereSurfaceFaceChord(minimumBoth, maximumV);
            result.metric = float4(
                sphereSurfaceQuadrilateralAreaSquareMeters(minimumBoth, maximumU, maximumBoth, maximumV, probe.radiusMeters),
                sphereSurfaceEdgeLengthMeters(chordU, probe.radiusMeters));
            result.secondLengthAndTransport.xy = sphereSurfaceEdgeLengthMeters(chordV, probe.radiusMeters);
            const SphereSurfaceProjection sourcePoint = probe.otherCoordinateAndModes.w == 2
                ? projectSphereSurfaceTile(probe.tile, uint2(probe.bounds.x - 1, probe.bounds.y + 1))
                : minimumBoth;
            const SphereSurfaceTangentFrame sourceFrame = sphereSurfaceTangentFrame(face, sourcePoint);
            const SphereSurfaceTangentFrame edgeFrame = sphereSurfaceEdgeFrame(face, minimumBoth, maximumV, chordV);
            const float2x2 sourceToEdge = sphereSurfaceTransportToFrame(sourceFrame, edgeFrame);
            result.firstTangent = float4(sourceFrame.firstTangent, 0.0);
            result.secondTangent = float4(sourceFrame.secondTangent, 0.0);
            result.edgeNormal = float4(-edgeFrame.secondTangent, 0.0);
            if (probe.otherCoordinateAndModes.w != 0) {
                const SphereSurfaceTangentFrame otherFrame = sphereSurfaceTangentFrame(
                    kSphereSurfaceFaceFrames[probe.otherTile.cubeFaceIndex],
                    projectSphereSurfaceTile(probe.otherTile, probe.otherCoordinateAndModes.xy));
                const float2x2 otherToEdge = sphereSurfaceTransportToFrame(otherFrame, edgeFrame);
                const float2x2 rotation = mul(transpose(otherToEdge), sourceToEdge);
                result.secondLengthAndTransport.zw = rotation[0];
                result.transportSecondRow.xy = rotation[1];
            }
        }
    }
    result.directionHigh.xyz = earthFixedDirection.high;
    result.directionLow.xyz = earthFixedDirection.low;
    if (mode != 0) {
        const GpuPlanetDelaunayTriangleTopology triangle = delaunayTopology[probe.triangleIndex];
        const DoubleSingleGeometryVector weights = planetDelaunayBarycentricWeights(triangle, earthFixedDirection);
        result.firstTangent = float4(weights.high, 0.0);
        result.secondTangent = float4(weights.low, 0.0);
        result.cellIndices = triangle.cellIndices;
    }
    results[index] = result;
}
