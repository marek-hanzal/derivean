// Shared uniform layout, upper-hemisphere octahedral projection, and 5-lobe directional hemisphere ambient GI
// evaluation for physically-based aurora borealis/australis and mesopause night-sky airglow.
#pragma once

// Matches AuroraAirglowPassUniforms in AuroraAirglowUniforms.hpp byte-for-byte (192 bytes).
struct AuroraAirglowPassUniforms {
    float4 worldLookAndElapsedSeconds;
    float4 worldRightAndScaleHeightMeters;
    float4 worldUpAndEmissionScale;
    float4 observerPositionAndPlanetRadiusMeters;
    float4 sunDirectionAndOccluderRadiusMeters;
    float4 previousWorldLookAndCloudCoverage;
    float4 previousWorldRightAndVerticalTransmittance;
    float4 previousWorldUpAndHistoryValid;
    float4 chartEastWorldAndReserved;
    float4 chartUpWorldAndReserved;
    float4 chartSouthWorldAndReserved;
    uint4 dimensionsAndFrameIndex;
};

// Maps a chart-space upper-hemisphere direction (x = East, y = Up >= 0, z = South) bijectively onto [0, 1]^2
// via 45-degree-rotated half-octahedral projection with zero wasted corner texels and continuous horizon edges.
float2 encodeUpperHemisphereOctahedralCoordinate(float3 chartDirectionUnit) {
    const float clampedUp = max(chartDirectionUnit.y, 0.0);
    const float manhattanLength = max(abs(chartDirectionUnit.x) + clampedUp + abs(chartDirectionUnit.z), 1.0e-6);
    const float projectedEast = chartDirectionUnit.x / manhattanLength;
    const float projectedSouth = chartDirectionUnit.z / manhattanLength;
    return saturate(float2(0.5 * (projectedEast + projectedSouth) + 0.5, 0.5 * (projectedEast - projectedSouth) + 0.5));
}

// Inverse of encodeUpperHemisphereOctahedralCoordinate returning the unnormalized half-octahedron surface vector
// so callers can compute both the unit direction and exact differential solid angle dOmega = 2 * du * dv / ||p||^3.
float3 decodeUpperHemisphereOctahedralVector(float2 textureCoordinate) {
    const float centeredU = 2.0 * saturate(textureCoordinate.x) - 1.0;
    const float centeredV = 2.0 * saturate(textureCoordinate.y) - 1.0;
    const float projectedEast = 0.5 * (centeredU + centeredV);
    const float projectedSouth = 0.5 * (centeredU - centeredV);
    const float projectedUp = max(1.0 - (abs(projectedEast) + abs(projectedSouth)), 0.0);
    return float3(projectedEast, projectedUp, projectedSouth);
}

// Evaluates smooth cosine-weighted hemispherical aurora + airglow irradiance (in DeRivean's E / pi convention)
// along a chart-space unit normal from the 5 pre-reduced directional lobes:
// [0] = +Up (Zenith), [1] = +East, [2] = -East, [3] = +South, [4] = -South.
float3 evaluateAuroraAmbientIrradianceFromLobes(
    float3 chartNormalUnit, float3 zenithLobeRgb, float3 positiveEastLobeRgb, float3 negativeEastLobeRgb,
    float3 positiveSouthLobeRgb, float3 negativeSouthLobeRgb
) {
    const float3 squaredComponents = chartNormalUnit * chartNormalUnit;
    const float upwardWeight = chartNormalUnit.y > 0.0 ? squaredComponents.y : 0.0;
    const float3 eastLobe = chartNormalUnit.x >= 0.0 ? positiveEastLobeRgb : negativeEastLobeRgb;
    const float3 southLobe = chartNormalUnit.z >= 0.0 ? positiveSouthLobeRgb : negativeSouthLobeRgb;
    return max(zenithLobeRgb * upwardWeight + eastLobe * squaredComponents.x + southLobe * squaredComponents.z,
               float3(0.0, 0.0, 0.0));
}
