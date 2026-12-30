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
//                     z = farUphillElevationMeters, w = broadSlopeGradient (<= 0 disables operator).
float evaluateUndercutTerraceLedge3D(float3 chartPointMeters, float sculptedSignedDistanceMeters,
                                     GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
                                     float bandACarvingEnvelope, float4 terraceStepProfile, float fluteNoise,
                                     inout float undercutRecessWeightInOut, inout float ledgeProtrusionWeightInOut) {
    const float maximumLipOverhangMeters = max(recipe.pass3ArchAndPrecipitate.z, 0.0);
    const float broadSlopeGradient = terraceStepProfile.w;
    if (maximumLipOverhangMeters <= 0.05 || broadSlopeGradient <= 0.12) {
        return sculptedSignedDistanceMeters;
    }

    const float centerElevationMeters = columnContext.elevationAndWater.x;
    const float downhillRecessedElevationMeters = terraceStepProfile.x;
    const float uphillRimElevationMeters = terraceStepProfile.y;
    const float farUphillElevationMeters = terraceStepProfile.z;

    const float terraceStepRiseMeters = uphillRimElevationMeters - downhillRecessedElevationMeters;
    const float stepRiseGate = smoothstep(1.15, 2.95, terraceStepRiseMeters);
    const float corridorWallGate = smoothstep(0.05, 0.32, saturate(columnContext.gatesAndExposure.y));
    const float slopeActivationGate = smoothstep(0.14, 0.40, broadSlopeGradient);
    const float ledgeActivity = stepRiseGate * corridorWallGate * slopeActivationGate *
                                saturate(columnContext.gatesAndExposure.z) * saturate(bandACarvingEnvelope);
    if (ledgeActivity <= 1.0e-4) {
        return sculptedSignedDistanceMeters;
    }

    // Strictly 1-Lipschitz recessed back wall & continuing lower pool floor: taking smooth-min(center, downhill)
    // guarantees horizontal gradient <= max(|grad h|, |grad h_down|) everywhere while preserving upper pools cleanly.
    const float recessedBedElevationMeters =
        polynomialSmoothMin(centerElevationMeters, downhillRecessedElevationMeters, 0.45);
    const float effectiveBackElevationMeters =
        lerp(centerElevationMeters, recessedBedElevationMeters, ledgeActivity);
    const float effectiveBackSlope =
        max(max(2.4, max(columnContext.elevationAndWater.w, 0.0)), max(broadSlopeGradient, terraceStepRiseMeters * 0.38));
    const float backWallSignedDistanceMeters =
        (chartPointMeters.y - effectiveBackElevationMeters) * rsqrt(1.0 + effectiveBackSlope * effectiveBackSlope);

    // Strictly 1-Lipschitz solid horizontal projecting ledge slab (minimum 1.25 m thick -> zero hollow shells).
    const float upperRimSurfaceElevationMeters =
        polynomialSmoothMax(centerElevationMeters, uphillRimElevationMeters, 0.45);
    const float ledgeTopElevationMeters =
        lerp(centerElevationMeters, upperRimSurfaceElevationMeters, ledgeActivity);
    const float ledgeThicknessMeters = clamp(maximumLipOverhangMeters * 0.78, 1.25, 1.55);
    const float ledgeUndersideElevationMeters = ledgeTopElevationMeters - ledgeThicknessMeters;
    const float slabSlopeNormalization = rsqrt(1.0 + effectiveBackSlope * effectiveBackSlope * 0.35);
    const float topPlaneSignedDistanceMeters = (chartPointMeters.y - ledgeTopElevationMeters) * slabSlopeNormalization;
    const float undersidePlaneSignedDistanceMeters =
        (ledgeUndersideElevationMeters - chartPointMeters.y) * slabSlopeNormalization;

    // Scalloped front lip cutoff bounded to |grad| <= 0.85 so sphere tracing never oversteps across curved bays.
    const float fluteProjectionMeters = (fluteNoise - 0.65) * 0.36;
    const float frontLipSignedDistanceMeters =
        (farUphillElevationMeters - uphillRimElevationMeters - 0.88) * 0.34 - fluteProjectionMeters;

    const float slabVerticalSignedDistanceMeters =
        polynomialSmoothMax(topPlaneSignedDistanceMeters, undersidePlaneSignedDistanceMeters, 0.24);
    const float overhangSlabSignedDistanceMeters =
        polynomialSmoothMax(slabVerticalSignedDistanceMeters, frontLipSignedDistanceMeters, 0.28);
    const float terraceUnionSignedDistanceMeters =
        polynomialSmoothMin(backWallSignedDistanceMeters, overhangSlabSignedDistanceMeters, 0.38);

    const float insideUndercutZone =
        smoothstep(-0.15, 0.55, ledgeUndersideElevationMeters + 0.35 - chartPointMeters.y) *
        (1.0 - smoothstep(-0.35, 0.45, frontLipSignedDistanceMeters));
    undercutRecessWeightInOut = max(undercutRecessWeightInOut, ledgeActivity * insideUndercutZone);

    const float onProjectingLip =
        smoothstep(-0.55, 0.15, chartPointMeters.y - ledgeUndersideElevationMeters) *
        (1.0 - smoothstep(-0.20, 0.55, abs(frontLipSignedDistanceMeters)));
    ledgeProtrusionWeightInOut = max(ledgeProtrusionWeightInOut, ledgeActivity * onProjectingLip);

    return lerp(sculptedSignedDistanceMeters, terraceUnionSignedDistanceMeters, smoothstep(0.0, 0.35, ledgeActivity));
}
