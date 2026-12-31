#pragma once

#include "terrain-archetypes/constant/RegionalArchetypeCompositionTable.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalArchetypeVolumeBuilder.hpp"
#include "terrain-archetypes/fn/InternalBolideAndAreniteProjections.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeFluid.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeProjection.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorFluid.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorProjection.hpp"
#include "terrain-archetypes/fn/InternalOrogenicAndGlacialProjections.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionFluid.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionProjection.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/LocalFeatureArchetypeResult.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>

namespace derivean::engine::terrainArchetypes::detail {

// Layer 5 unified land archetype channel evaluator composing Layer 2 macro landforms with Layer 5 matter projections
// and the single shared ArchetypeVolumeSample builder.
[[nodiscard]] inline LocalFeatureArchetypeResult evaluateLandArchetypeChannel(
    ArchetypeIdentifier identifier, const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double threeDimensionalGate,
    double horizontalFilterWidthMeters = 0.25) noexcept {
    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const RegionalArchetypeComposition& composition = lookupRegionalArchetypeComposition(identifier);
    const double nyquist = composition.threeDimensionalNyquistWavelengthMeters > 0.0
                               ? evaluateWavelengthNyquistWeight(composition.threeDimensionalNyquistWavelengthMeters,
                                                                 safeFilterWidthMeters)
                               : (1.0 - evaluateHermiteSmoothStep(1.2, 5.5, safeFilterWidthMeters));
    const double detailScale = composition.threeDimensionalMacroAmplitudeMeters * nyquist * threeDimensionalGate;

    switch (identifier) {
    case ArchetypeIdentifier::OrogenicFoldBelt: {
        const auto macro =
            evaluateOrogenicFoldBeltMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
        const double sculpted = baseElevationMeters + macro.reliefMeters;
        const OrogenicReliefPointSample point{
            macro.reliefMeters,      macro.talusApronWeight,   macro.cirqueBowlWeight, macro.primaryRidgeFraction,
            macro.foliationPhase,    macro.couloirConcavity,   macro.buttressExposure, macro.structuralBenchMask,
            macro.valleyFloorWeight, macro.channelBenchWeight,
        };
        const double gate =
            evaluateHermiteSmoothStep(baseElevationMeters - 56.0, baseElevationMeters + 220.0, sculpted);
        return buildLandArchetypeLocalFeatureResult(queryElevationMeters, sculpted,
                                                    projectOrogenicFoldBeltSurfaceMatter(queryPositionMeters, sculpted,
                                                                                         macro.macroUpwardNormalCosine,
                                                                                         point, worldContext, false),
                                                    worldContext, detailScale * gate);
    }
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        const auto macro =
            evaluateStratifiedIncisionMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
        const double sculpted = baseElevationMeters + macro.reliefMeters;
        const double canyonDepth = std::max(0.0, macro.caprockElevationOffsetMeters - macro.reliefMeters);
        const double gate = evaluateHermiteSmoothStep(8.0, 22.0, canyonDepth) *
                            (1.0 - evaluateHermiteSmoothStep(530.0, 560.0, canyonDepth));
        return buildLandArchetypeLocalFeatureResult(
            queryElevationMeters, sculpted,
            projectStratifiedIncisionSurfaceMatter(queryPositionMeters, sculpted, macro.macroUpwardNormalCosine,
                                                   macro.caprockElevationOffsetMeters, macro.trunkNormalizedCoordinate,
                                                   worldContext, macro.talusFanWeight, macro.verticalFluteMask),
            worldContext, detailScale * gate, buildStratifiedIncisionFluidSample(macro.point, worldContext));
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        const auto macro =
            evaluateGlacialCryosphereMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
        const double sculpted = baseElevationMeters + macro.reliefMeters;
        const GlacialCryospherePointSample point{
            macro.reliefMeters,         macro.combinedWallCoordinate, macro.medialMoraineWeight,
            macro.lateralMoraineWeight, macro.crevasseDepthFraction,  macro.crevasseRimWeight,
            macro.ogiveBlueIceFraction, macro.nunatakExposure,        macro.wallRockTrimlineMask,
            macro.couloirSnowMask,      macro.tongueIceMask,
        };
        const double gate = std::max(evaluateHermiteSmoothStep(0.10, 0.42, macro.crevasseDepthFraction),
                                     evaluateHermiteSmoothStep(0.28, 0.68, macro.nunatakExposure));
        return buildLandArchetypeLocalFeatureResult(queryElevationMeters, sculpted,
                                                    projectGlacialCryosphereSurfaceMatter(queryPositionMeters, sculpted,
                                                                                          macro.macroUpwardNormalCosine,
                                                                                          point, worldContext),
                                                    worldContext, detailScale * gate);
    }
    case ArchetypeIdentifier::JointedArenitePillarField: {
        const auto macro =
            evaluateJointedAreniteMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
        const double sculpted = baseElevationMeters + macro.reliefMeters;
        const JointedArenitePointSample point{
            macro.reliefMeters,
            macro.chasmFloorElevationOffsetMeters,
            macro.heightAboveChasmFloorMeters,
            macro.massifClusterMask,
            macro.pillarWallMask,
            macro.pillarSummitMask,
            macro.talusApronMask,
            macro.fluteStreakPhase,
            macro.towerToneSeed,
        };
        const double gate = evaluateHermiteSmoothStep(9.0, 18.0, macro.heightAboveChasmFloorMeters) *
                            (1.0 - 0.90 * macro.pillarSummitMask);
        return buildLandArchetypeLocalFeatureResult(queryElevationMeters, sculpted,
                                                    projectJointedAreniteSurfaceMatter(queryPositionMeters, sculpted,
                                                                                       macro.macroUpwardNormalCosine,
                                                                                       point, worldContext),
                                                    worldContext, detailScale * gate);
    }
    case ArchetypeIdentifier::CarbonateCascadeTerrace: {
        const auto macro =
            evaluateCarbonateCascadeMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
        const double sculpted = baseElevationMeters + macro.reliefMeters;
        const double gate = evaluateHermiteSmoothStep(0.18, 0.72, macro.point.damCurtainWallMask) *
                            macro.point.corridorInteriorMask *
                            (1.0 - evaluateHermiteSmoothStep(0.05, 0.30, macro.point.poolWaterMask));
        return buildLandArchetypeLocalFeatureResult(
            queryElevationMeters, sculpted,
            projectCarbonateCascadeSurfaceMatter(queryPositionMeters, sculpted, macro.macroUpwardNormalCosine,
                                                 macro.point, worldContext),
            worldContext, detailScale * gate, buildCarbonateCascadeFluidSample(macro.point, worldContext));
    }
    case ArchetypeIdentifier::HumusCanopyFloor: {
        const auto macro =
            evaluateHumusCanopyFloorMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
        const double sculpted = baseElevationMeters + macro.point.reliefMeters;
        const double gate = (1.0 - evaluateHermiteSmoothStep(0.02, 0.25, macro.point.streamWaterMask)) *
                            evaluateHermiteSmoothStep(0.18, 0.56, macro.point.cutBankWallMask);
        return buildLandArchetypeLocalFeatureResult(
            queryElevationMeters, sculpted,
            projectHumusCanopyFloorSurfaceMatter(queryPositionMeters, sculpted, macro.macroUpwardNormalCosine,
                                                 macro.point, worldContext),
            worldContext, detailScale * gate, buildHumusCanopyFloorFluidSample(macro.point, worldContext));
    }
    case ArchetypeIdentifier::BolideImpactField: {
        const auto macro =
            evaluateBolideImpactMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
        const double sculpted = baseElevationMeters + macro.point.reliefMeters;
        const double gate = std::max({evaluateHermiteSmoothStep(0.24, 0.72, macro.point.rimScarpMask),
                                      evaluateHermiteSmoothStep(0.22, 0.68, macro.point.centralUpliftMask),
                                      0.65 * evaluateHermiteSmoothStep(0.45, 0.85, macro.point.radialRidgeCrestMask)}) *
                            (1.0 - 0.85 * macro.point.craterFloorMask);
        return buildLandArchetypeLocalFeatureResult(queryElevationMeters, sculpted,
                                                    projectBolideImpactSurfaceMatter(queryPositionMeters, sculpted,
                                                                                     macro.macroUpwardNormalCosine,
                                                                                     macro.point, worldContext),
                                                    worldContext, detailScale * gate);
    }
    default:
        return LocalFeatureArchetypeResult{};
    }
}

} // namespace derivean::engine::terrainArchetypes::detail
