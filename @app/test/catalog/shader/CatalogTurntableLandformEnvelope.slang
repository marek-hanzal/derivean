// Lightweight analytical landform macro heightfields and aperture shapes shared by Pass 1 bake and Pass 3 resolvers
// (zero VolumeStack dependencies so dedicated fast resolvers stay compact and register-spill free).
#pragma once

#include "CatalogTurntableFrameTypes.slang"

struct CatalogLandformMacroSample {
    float solidBedElevationMeters;
    float2 terrainGradientHorizontal;
    float slopeGradient;
};

CatalogLandformMacroSample evaluateCatalogLandformMacroHeight(uint specimenKind, float2 horizontalMeters) {
    CatalogLandformMacroSample macroSample;
    macroSample.solidBedElevationMeters = 1.5;
    macroSample.terrainGradientHorizontal = float2(0.0, 0.0);
    macroSample.slopeGradient = 0.0;

    if (specimenKind == catalogSpecimenSandstonePillarTower) {
        const float2 shifted = horizontalMeters + float2(0.45 * sin(horizontalMeters.y * 0.24),
                                                         0.35 * cos(horizontalMeters.x * 0.22));
        const float radius = length(shifted);
        const float2 radialUnit = radius > 1.0e-4 ? (shifted / radius) : float2(1.0, 0.0);
        const float clampedArgument = clamp((radius - 4.7) * 0.72, -14.0, 14.0);
        const float sigmoid = 1.0 / (1.0 + exp(clampedArgument));
        const float towerSlopeRadial = -16.2 * 0.72 * sigmoid * (1.0 - sigmoid);
        macroSample.solidBedElevationMeters = 2.0 + 16.2 * sigmoid - 0.10 * radius;
        macroSample.terrainGradientHorizontal = radialUnit * (towerSlopeRadial - 0.10);
    } else if (specimenKind == catalogSpecimenPrismaticColumnCluster) {
        // Iconic stepped organ-pipe basalt spire/dome rising from low foreground stepping columns (~1.6 m) to towering
        // 14 m central vertical pipes with steep natural flanks (zero vertical cutout cake walls, zero flat summit).
        const float2 offset = horizontalMeters - float2(-1.4, -1.1);
        const float2 scaled = float2(offset.x / 1.04, offset.y / 0.90);
        const float radialSmoothMeters = sqrt(dot(scaled, scaled) + 0.36);
        const float coneDeltaMeters = 13.4 - 1.06 * radialSmoothMeters;
        const float smoothFloorMeters = 0.5 * (coneDeltaMeters + sqrt(coneDeltaMeters * coneDeltaMeters + 1.44));
        const float gentleRidgeTilt = -0.14 * offset.x + 0.08 * offset.y;
        macroSample.solidBedElevationMeters = 1.45 + smoothFloorMeters + clamp(gentleRidgeTilt, -1.2, 1.2);

        const float floorDerivative =
            0.5 * (1.0 + coneDeltaMeters * rsqrt(coneDeltaMeters * coneDeltaMeters + 1.44));
        const float radialFactor = -1.06 * floorDerivative / radialSmoothMeters;
        const float tiltActive = abs(gentleRidgeTilt) < 1.2 ? 1.0 : 0.0;
        macroSample.terrainGradientHorizontal = float2(
            radialFactor * (offset.x / (1.04 * 1.04)) - 0.14 * tiltActive,
            radialFactor * (offset.y / (0.90 * 0.90)) + 0.08 * tiltActive);
    } else if (specimenKind == catalogSpecimenStratifiedCanyonWall) {
        const float curveOffset = 2.6 * cos(horizontalMeters.x * 0.14);
        const float cliffCoordinate = -(horizontalMeters.y - curveOffset);
        const float mainWall = 1.0 / (1.0 + exp(-clamp((cliffCoordinate + 1.2) * 0.44, -14.0, 14.0)));
        const float upperBench = 1.0 / (1.0 + exp(-clamp((cliffCoordinate - 4.8) * 0.72, -14.0, 14.0)));
        macroSample.solidBedElevationMeters = 1.8 + 10.8 * mainWall + 4.4 * upperBench;
        const float derivativeWall =
            10.8 * 0.44 * mainWall * (1.0 - mainWall) + 4.4 * 0.72 * upperBench * (1.0 - upperBench);
        macroSample.terrainGradientHorizontal =
            float2(derivativeWall * (-2.6 * 0.14 * sin(horizontalMeters.x * 0.14)), -derivativeWall);
    } else if (specimenKind == catalogSpecimenRockyRidgeArch) {
        const float crossAxis = horizontalMeters.y + 0.8 * sin(horizontalMeters.x * 0.16);
        const float alongDecay = exp(-(horizontalMeters.x * horizontalMeters.x) / 145.0);
        const float finProfile = exp(-(crossAxis * crossAxis) / 18.0);
        macroSample.solidBedElevationMeters = 1.6 + 15.4 * finProfile * (0.28 + 0.72 * alongDecay);
        const float crossDerivative = -2.0 * crossAxis / 18.0;
        const float alongDerivativeX = -2.0 * horizontalMeters.x / 145.0;
        const float curveDerivativeX = 0.8 * 0.16 * cos(horizontalMeters.x * 0.16);
        const float heightFactor = 15.4 * finProfile;
        const float finModulation = 0.28 + 0.72 * alongDecay;
        macroSample.terrainGradientHorizontal = float2(
            heightFactor * (finModulation * crossDerivative * curveDerivativeX + 0.72 * alongDecay * alongDerivativeX),
            heightFactor * finModulation * crossDerivative);
    }

    macroSample.slopeGradient = length(macroSample.terrainGradientHorizontal);
    return macroSample;
}

float evaluateCatalogNaturalArchApertureMeters(float3 chartPointMeters) {
    const float halfSpanMeters = 4.3;
    const float halfHeightMeters = 4.1;
    const float heightInArch = chartPointMeters.y - 1.75;
    const float normalizedHorizontal = chartPointMeters.x / halfSpanMeters;
    const float normalizedVertical = (heightInArch - halfHeightMeters * 0.78) / halfHeightMeters;
    const float vaultCrossSection =
        (sqrt(normalizedHorizontal * normalizedHorizontal + normalizedVertical * normalizedVertical) - 1.0) *
        min(halfSpanMeters, halfHeightMeters);
    return max(max(vaultCrossSection, -heightInArch), abs(chartPointMeters.z) - 9.0);
}
