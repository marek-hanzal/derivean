// C1-continuous recessed-fissure rim bevel, 2D-strip radiative solid-angle form factor, and symmetric-union hairline
// ember proximity accumulator shared by rank-invariant all-neighbor Voronoi wall queries.
// Zero first derivative at both clearDistance = 0 and clearDistance = 2.20 m.
#pragma once

void accumulateVoronoiFissureWallInfluence(
    float edgeDistanceMeters, float riftHalfWidthMeters, float3 wallDirectionWorldUnit,
    inout float3 rimPerturbationWorldInOut, inout float3 fluxVectorWorldInOut, inout float totalSolidAngleInOut,
    inout float emberProximityInOut
) {
    const float clearDistanceMeters = edgeDistanceMeters - riftHalfWidthMeters;
    if (clearDistanceMeters >= 2.20) {
        return;
    }
    const float clampedClearMeters = max(clearDistanceMeters, 0.0);
    const float lipRise = smoothstep(0.0, 0.16, clampedClearMeters);
    const float lipFall = 1.0 - smoothstep(0.16, 0.68, clampedClearMeters);
    const float rimOuterRoll =
        smoothstep(0.35, 0.85, clampedClearMeters) * (1.0 - smoothstep(0.85, 1.85, clampedClearMeters));
    rimPerturbationWorldInOut += wallDirectionWorldUnit * (1.22 * lipRise * lipFall - 0.24 * rimOuterRoll);

    // 2D recessed-strip solid-angle form factor W*H / (r^2 + W*H + 0.04) with C1 horizon taper at 0 and 2.20 m.
    const float effectiveStripWidthMeters = max(2.0 * riftHalfWidthMeters, 0.30);
    const float effectiveWallDepthMeters = clamp(0.18 + 0.22 * riftHalfWidthMeters, 0.18, 0.48);
    const float stripAreaMetersSquared = effectiveStripWidthMeters * effectiveWallDepthMeters;
    const float horizonVisibilityTaper = 1.0 - smoothstep(0.0, 2.20, clampedClearMeters);
    const float edgeSolidAngle =
        (stripAreaMetersSquared / (clampedClearMeters * clampedClearMeters + stripAreaMetersSquared + 0.04)) *
        horizonVisibilityTaper;
    fluxVectorWorldInOut += wallDirectionWorldUnit * edgeSolidAngle;
    totalSolidAngleInOut += edgeSolidAngle;

    const float localEmberProximity = 1.0 - smoothstep(0.08, 2.20, clampedClearMeters);
    emberProximityInOut = 1.0 - (1.0 - emberProximityInOut) * (1.0 - localEmberProximity);
}
