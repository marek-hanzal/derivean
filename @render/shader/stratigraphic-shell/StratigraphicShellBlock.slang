// GPU-aligned 16-byte stratigraphic shell profile structures shared identically between CPU Band B meshlet
// compilation (@engine/src/breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp) and Slang Band B shell
// raymarching (Policarpo, Oliveira, and Comba 2005; docs/credits.md).
#pragma once

static const uint maximumStratigraphicShellHorizons = 16u;

struct StratigraphicHorizonRecord {
    // x: bottomElevationMeters, y: topElevationMeters, z: recessionOffsetMeters, w: cementationFraction [0..1].
    float4 elevationRecessionAndCementation;
    // x: dryAlbedoRed, y: dryAlbedoGreen, z: dryAlbedoBlue, w: surfaceRoughness [0.05..0.99].
    float4 dryReflectanceAndRoughness;
    // x: wetDarkeningFactor [0..1], y: poreSaturationFraction [0..1], z: brittleDamageFraction [0..1],
    // w: beddingPartingSharpness [0..1].
    float4 wetnessDamageAndSharpness;
};

struct JointCleavageFrame {
    // xyz: primary joint unit normal in chart coordinates (east, elevation, south), w: spacing meters.
    float4 primaryJointNormalAndSpacingMeters;
    // xyz: secondary joint unit normal in chart coordinates, w: spacing meters.
    float4 secondaryJointNormalAndSpacingMeters;
    // xyz: bedding plane unit normal in chart coordinates, w: parting spacing meters.
    float4 beddingPlaneNormalAndSpacingMeters;
    // x: cleavageStepAmplitudeMeters, y: beddingPartingNotchDepthMeters, z: primaryJointStrength [0..1],
    // w: secondaryJointStrength [0..1].
    float4 cleavageModulationParameters;
};

struct CompiledStratigraphicShellBlock {
    // x: referenceOriginEastMeters, y: referenceOriginSouthMeters,
    // z: beddingDipGradientEast, w: beddingDipGradientSouth.
    float4 referenceOriginAndDipGradients;
    // x: maximumShellRecessionMeters, y: nearTransitionStartMeters (3000 m),
    // z: nearTransitionEndMeters, w: farTransitionStartMeters.
    float4 shellDepthAndTransitionMeters;
    // x: farTransitionEndMeters (60000 m), y: minimumElevationMeters, z: maximumElevationMeters, w: reservedZero.
    float4 farTransitionAndElevationBoundsMeters;
    uint horizonCount;
    uint blockFlags;
    uint reservedPaddingZero;
    uint reservedPaddingOne;
    JointCleavageFrame cleavageFrame;
    StratigraphicHorizonRecord horizons[maximumStratigraphicShellHorizons];
};

struct StratigraphicShellRaymarchGpuQuery {
    float4 entryPositionAndDistanceMeters;
    float4 macroWallUnitNormalAndReserved;
    float4 viewRayDirectionUnitAndReserved;
    float4 lightDirectionUnitAndReserved;
    uint shellBlockIndex;
    uint linearStepCount;
    uint binaryRefinementStepCount;
    uint shadowStepCount;
};

struct StratigraphicShellRaymarchResult {
    // xyz: hitPositionMeters, w: displacedRayDepthMeters.
    float4 hitPositionAndDisplacedDepthMeters;
    // xyz: surfaceUnitNormal, w: overhangSelfShadowVisibility.
    float4 surfaceNormalAndShadowVisibility;
    // xyz: effectiveAlbedoRedGreenBlue, w: effectiveRoughness.
    float4 effectiveAlbedoAndRoughness;
    float cementationFraction;
    float shellFadeWeight;
    uint hitHorizonIndex;
    uint hitValid;
};
