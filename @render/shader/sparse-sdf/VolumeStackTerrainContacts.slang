// General 3D surface-contact and undercut-terrace SDF operators: asymmetric gravitational contact aprons at the base of
// vertical blocks, pillars, and walls, plus independent solid horizontal 3D undercut terrace ledges projecting over
// recessed cavities (strictly 1-Lipschitz, thickness-bounded, zero named geological entities).
// References: Quilez (2013); Plummer & Busenberg (1982) (docs/credits.md).
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

// Asymmetric gravitational contact apron fillet radius (meters): smoothly widens where a protruding solid block or
// steep flank meets gentle ground (forming a concave scree/soil accumulation collar), while decaying cleanly toward
// upperEdgeRadiusMeters higher up the flank so upper angular rock faces remain crisp and overhangs are never sealed.
float computeGravitationalContactApronRadiusMeters(float heightAboveGroundMeters, float slopeGradient, float fluidMask,
                                                   float basalApronRadiusMeters, float upperEdgeRadiusMeters) {
    const float basalProximity = 1.0 - smoothstep(0.05, 1.35, max(heightAboveGroundMeters, 0.0));
    const float undergroundGuard = smoothstep(-0.85, -0.10, heightAboveGroundMeters);
    const float slopeRetention = 1.0 - smoothstep(0.72, 1.38, max(slopeGradient, 0.0));
    const float dryRetention = 1.0 - saturate(fluidMask);
    const float apronWeight = basalProximity * undergroundGuard * slopeRetention * dryRetention;
    return lerp(upperEdgeRadiusMeters, max(basalApronRadiusMeters, upperEdgeRadiusMeters), apronWeight);
}

// Basal gravitational contact-skirt radius for talus and soil mantle junctions against protruding rock bases.
float computeBasalMantleContactFilletRadiusMeters(float baseSignedDistanceMeters, float baseFilletRadiusMeters,
                                                  float maximumFilletRadiusMeters) {
    const float basalProximity = 1.0 - smoothstep(0.08, 1.45, max(baseSignedDistanceMeters, 0.0));
    const float undergroundGuard = smoothstep(-0.75, -0.05, baseSignedDistanceMeters);
    return lerp(baseFilletRadiusMeters, maximumFilletRadiusMeters, basalProximity * undergroundGuard);
}

// Independent 3D undercut terrace ledge operator: recesses the sloped step wall uphill so the lower floor continues
// beneath an open air/fluid undercut cavity, while projecting a solid thickness-bounded horizontal upper ledge slab
// forward from the upper terrace rim with fluted rimstone overhang geometry (zero hollow shells, zero floating bridges).
// terraceStepProfile: x = downhillRecessedElevationMeters, y = uphillRimElevationMeters,
//                     z = reserved, w = broadSlopeGradient (<= 0 disables operator).
float evaluateUndercutTerraceLedge3D(float3 chartPointMeters, float sculptedSignedDistanceMeters,
                                     GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
                                     float bandACarvingEnvelope, float4 terraceStepProfile, float fluteNoise,
                                     inout float undercutRecessWeightInOut, inout float ledgeProtrusionWeightInOut) {
    const float maximumLipOverhangMeters = max(recipe.pass3ArchAndPrecipitate.z, 0.0);
    if (maximumLipOverhangMeters <= 0.05 || terraceStepProfile.w <= 1.0e-4) {
        return sculptedSignedDistanceMeters;
    }

    const float centerElevationMeters = columnContext.elevationAndWater.x;
    const float downhillRecessedElevationMeters = terraceStepProfile.x;
    const float uphillRimElevationMeters = terraceStepProfile.y;

    // Pure 1-Lipschitz CSG undercut terrace ledge built strictly from fixed-radius smooth extrema: zero outer lerp,
    // zero direction-vector stretch, zero spatially varying rsqrt(1 + slope^2)! On flat pools (uphill ~= downhill),
    // ledgeUnderside sits below recessedFloor so cavitySignedDistanceMeters > 0 everywhere (geometrically empty).
    const float corridorActivity =
        smoothstep(0.05, 0.35, saturate(columnContext.gatesAndExposure.y)) *
        saturate(columnContext.gatesAndExposure.z) * saturate(bandACarvingEnvelope);
    const float corridorRetractMeters = (1.0 - corridorActivity) * 4.0;

    const float upperRimSurfaceElevationMeters =
        polynomialSmoothMax(centerElevationMeters, uphillRimElevationMeters, 0.45);
    const float ledgeThicknessMeters = clamp(maximumLipOverhangMeters * 0.78, 1.25, 1.55);
    const float ledgeUndersideElevationMeters = upperRimSurfaceElevationMeters - ledgeThicknessMeters;
    const float recessedFloorElevationMeters =
        polynomialSmoothMin(centerElevationMeters, downhillRecessedElevationMeters, 0.45);

    // Constant 0.30 normalization guarantees |grad| <= sqrt(1 + 2.4^2) * 0.30 = 0.78 <= 1.0 everywhere in R^3.
    const float cavityCeilingSignedDistanceMeters = (chartPointMeters.y - ledgeUndersideElevationMeters) * 0.30;
    const float cavityFloorAndBackWallSignedDistanceMeters = (recessedFloorElevationMeters - chartPointMeters.y) * 0.30;
    const float cavitySignedDistanceMeters =
        polynomialSmoothMax(cavityCeilingSignedDistanceMeters, cavityFloorAndBackWallSignedDistanceMeters, 0.22) +
        corridorRetractMeters;
    const float carvedSignedDistanceMeters =
        polynomialSmoothMax(sculptedSignedDistanceMeters, -cavitySignedDistanceMeters, 0.24);

    // Strictly 1-Lipschitz solid horizontal projecting ledge slab (minimum 1.25 m thick -> zero hollow shells).
    // Gate the front lip by (center - downhillRecessed) so flat upper and lower pools stay strictly positive (+0.41 m,
    // zero floating ridges in the lower pool) while the upper dam wall projects a crisp fluted 3D overhang lip.
    const float topPlaneSignedDistanceMeters = (chartPointMeters.y - upperRimSurfaceElevationMeters) * 0.30;
    const float undersidePlaneSignedDistanceMeters = (ledgeUndersideElevationMeters - chartPointMeters.y) * 0.30;
    const float fluteProjectionMeters = (fluteNoise - 0.65) * 0.36;
    const float frontLipSignedDistanceMeters =
        (1.65 - (centerElevationMeters - downhillRecessedElevationMeters)) * 0.19 - fluteProjectionMeters * 0.65 +
        corridorRetractMeters;

    const float slabVerticalSignedDistanceMeters =
        polynomialSmoothMax(topPlaneSignedDistanceMeters, undersidePlaneSignedDistanceMeters, 0.20);
    const float overhangSlabSignedDistanceMeters =
        polynomialSmoothMax(slabVerticalSignedDistanceMeters, frontLipSignedDistanceMeters, 0.24);
    const float terraceUnionSignedDistanceMeters =
        polynomialSmoothMin(carvedSignedDistanceMeters, overhangSlabSignedDistanceMeters, 0.24 * corridorActivity);

    const float insideUndercutZone =
        smoothstep(-0.05, 0.45, -cavitySignedDistanceMeters) *
        (1.0 - smoothstep(-0.35, 0.45, frontLipSignedDistanceMeters));
    undercutRecessWeightInOut = max(undercutRecessWeightInOut, corridorActivity * insideUndercutZone);

    const float onProjectingLip =
        smoothstep(-0.55, 0.15, chartPointMeters.y - ledgeUndersideElevationMeters) *
        (1.0 - smoothstep(-0.20, 0.55, abs(frontLipSignedDistanceMeters)));
    ledgeProtrusionWeightInOut = max(ledgeProtrusionWeightInOut, corridorActivity * onProjectingLip);

    return terraceUnionSignedDistanceMeters;
}
