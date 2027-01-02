// Cohesive macro 2.5D land-corner elevation evaluator (268 lines): dispatches normalized regional archetype weights
// to each data-driven landform macro-relief kernel, accumulates preserved impact basin relief, and extracts Band A/B
// geological macro-coupling without redundant recipe synthesis when 3D overhang detail is Nyquist-filtered out.
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"

#include "branchless-math/fn/CompilerAssumptions.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/RegionalArchetypeCompositionTable.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "terrain-archetypes/fn/InternalPreservedImpactBasinRelief.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes {
namespace {

template <typename PointSample>
void storeCachedPointSample(ArchetypeCachedPointSample* cachedPointOut, ArchetypeIdentifier identifier,
                            double safeFilterWidthMeters, const PointSample& pointSample) noexcept {
    if (cachedPointOut == nullptr) {
        return;
    }
    cachedPointOut->cachedIdentifier = identifier;
    cachedPointOut->horizontalFilterWidthMeters = safeFilterWidthMeters;
    cachedPointOut->valid = true;
    cachedPointOut->payload = pointSample;
}

[[nodiscard]] double evaluateSingleArchetypeMacroReliefMeters(
    ArchetypeIdentifier identifier, const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    double clampedDetailBudget, double safeFilterWidthMeters, float& detailAmplitudeOut,
    ArchetypeCachedPointSample* cachedPointOut,
    const multiscaleField::MultiscaleFieldContext* multiscaleContext) noexcept {
    detailAmplitudeOut = 0.0f;
    const double threeDimensionalGate = detail::evaluateThreeDimensionalFilterGate(safeFilterWidthMeters);
    double landDetailScale = 0.0;
    if (threeDimensionalGate > 0.0) {
        const RegionalArchetypeComposition& composition = lookupRegionalArchetypeComposition(identifier);
        const double landNyquist = composition.threeDimensionalNyquistWavelengthMeters > 0.0
                                       ? detail::evaluateWavelengthNyquistWeight(
                                             composition.threeDimensionalNyquistWavelengthMeters, safeFilterWidthMeters)
                                       : (1.0 - detail::evaluateHermiteSmoothStep(1.2, 5.5, safeFilterWidthMeters));
        landDetailScale = composition.threeDimensionalMacroAmplitudeMeters * landNyquist * threeDimensionalGate;
    }
    switch (identifier) {
    case ArchetypeIdentifier::Fallback:
    case ArchetypeIdentifier::MoltenSilicateOcean:
        return 0.0;
    case ArchetypeIdentifier::LiquidWaterOcean: {
        const double planetRadiusMeters = detail::resolveSafePlanetRadiusMeters(worldContext);
        const core::Vector3Double surfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);
        const double nyquist = 1.0 - detail::evaluateHermiteSmoothStep(1.25, 6.0, safeFilterWidthMeters);
        const double waterDepth = detail::sanitizeNonNegativeDouble(worldContext.waterDepthMeters);
        const double shallowFade =
            1.0 - detail::evaluateHermiteSmoothStep(5.0, seabedMicroReliefFadeDepthMeters, waterDepth);
        const double noise = detail::evaluateSmoothLatticeNoiseSigned(surfaceMeters, seabedMicroReliefScaleMeters,
                                                                      worldContext.planetSeed ^ 0x53454142454431ULL);
        return seabedMicroReliefAmplitudeMeters * noise * shallowFade *
               std::clamp(clampedDetailBudget * nyquist, 0.0, 1.0);
    }
    case ArchetypeIdentifier::OrogenicFoldBelt: {
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed);
        const auto axisWeights =
            detail::computeOrogenicAxisWeights(unitDirection, worldContext.tectonicStrikeWorldUnit, frames);
        const auto point = detail::evaluateOrogenicReliefPoint(unitDirection, worldContext, safeFilterWidthMeters,
                                                               frames, axisWeights, multiscaleContext);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        if (landDetailScale > 0.0) {
            const double baseElevation = detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
            const double cliffGate = detail::evaluateHermiteSmoothStep(baseElevation - 56.0, baseElevation + 220.0,
                                                                       baseElevation + point.reliefMeters);
            detailAmplitudeOut = static_cast<float>(landDetailScale * cliffGate);
        }
        return point.reliefMeters;
    }
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x5354524154494631ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x5354524154494632ULL);
        const auto point =
            detail::evaluateStratifiedIncisionPoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        if (landDetailScale > 0.0) {
            const double canyonDepth = std::max(0.0, point.caprockElevationOffsetMeters - point.reliefMeters);
            const double cliffGate = detail::evaluateHermiteSmoothStep(8.0, 22.0, canyonDepth) *
                                     (1.0 - detail::evaluateHermiteSmoothStep(530.0, 560.0, canyonDepth));
            detailAmplitudeOut = static_cast<float>(landDetailScale * cliffGate);
        }
        return point.reliefMeters;
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x474C414349414C31ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x474C414349414C32ULL);
        const auto point =
            detail::evaluateGlacialCryospherePoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        if (landDetailScale > 0.0) {
            const double featureGate =
                std::max(detail::evaluateHermiteSmoothStep(0.10, 0.42, point.crevasseDepthFraction),
                         detail::evaluateHermiteSmoothStep(0.28, 0.68, point.nunatakExposure));
            detailAmplitudeOut = static_cast<float>(landDetailScale * featureGate);
        }
        return point.reliefMeters;
    }
    case ArchetypeIdentifier::JointedArenitePillarField: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4152454E49544531ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4152454E49544532ULL);
        const auto point = detail::evaluateJointedArenitePoint(unitDirection, worldContext, safeFilterWidthMeters,
                                                               basis, frames, multiscaleContext);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        if (landDetailScale > 0.0) {
            const double shaftGate = detail::evaluateHermiteSmoothStep(9.0, 18.0, point.heightAboveChasmFloorMeters) *
                                     (1.0 - 0.90 * point.pillarSummitMask);
            detailAmplitudeOut = static_cast<float>(landDetailScale * shaftGate);
        }
        return point.reliefMeters;
    }
    case ArchetypeIdentifier::CarbonateCascadeTerrace: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4341534341444531ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4341534341444532ULL);
        const auto point =
            detail::evaluateCarbonateCascadePoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        if (landDetailScale > 0.0) {
            const double curtainGate = detail::evaluateHermiteSmoothStep(0.18, 0.72, point.damCurtainWallMask) *
                                       point.corridorInteriorMask *
                                       (1.0 - detail::evaluateHermiteSmoothStep(0.05, 0.30, point.poolWaterMask));
            detailAmplitudeOut = static_cast<float>(landDetailScale * curtainGate);
        }
        return point.reliefMeters;
    }
    case ArchetypeIdentifier::HumusCanopyFloor: {
        const auto& basis =
            detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ detail::humusCanopyFloorBasisSeedSalt);
        const auto& frames =
            detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ detail::humusCanopyFloorFrameSeedSalt);
        const auto point =
            detail::evaluateHumusCanopyFloorPoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        if (landDetailScale > 0.0) {
            const double streamExclusion = 1.0 - detail::evaluateHermiteSmoothStep(0.02, 0.25, point.streamWaterMask);
            const double bankGate =
                streamExclusion * std::max(detail::evaluateHermiteSmoothStep(0.14, 0.56, point.cutBankWallMask),
                                           detail::evaluateHermiteSmoothStep(0.12, 0.56, point.moundSlumpMask));
            detailAmplitudeOut = static_cast<float>(landDetailScale * bankGate);
        }
        return point.reliefMeters;
    }
    case ArchetypeIdentifier::BolideImpactField: {
        const auto& frames =
            detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ detail::bolideImpactFrameSeedSalt);
        const auto point =
            detail::evaluateBolideImpactPoint(unitDirection, worldContext, safeFilterWidthMeters, frames);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        if (landDetailScale > 0.0) {
            const double scarpGate =
                std::max({detail::evaluateHermiteSmoothStep(0.24, 0.72, point.rimScarpMask),
                          detail::evaluateHermiteSmoothStep(0.22, 0.68, point.centralUpliftMask),
                          0.65 * detail::evaluateHermiteSmoothStep(0.45, 0.85, point.radialRidgeCrestMask)}) *
                (1.0 - 0.85 * point.craterFloorMask);
            detailAmplitudeOut = static_cast<float>(landDetailScale * scarpGate);
        }
        return point.reliefMeters;
    }
    }
    branchlessMath::markUnreachable();
}

} // namespace

ArchetypeLandCornerElevationSample evaluateArchetypeLandCornerElevationSample(
    const core::Vector3Double& surfaceDirectionUnit, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, double clampedDetailBudget, double horizontalFilterWidthMeters,
    ArchetypeCachedPointSample* cachedPointOut, std::nullptr_t,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState,
    bool applyBandBGeologicalProjection, const multiscaleField::MultiscaleFieldContext* multiscaleContext) noexcept {
    if (cachedPointOut != nullptr) {
        cachedPointOut->valid = false;
        cachedPointOut->cachedIdentifier = ArchetypeIdentifier::Fallback;
        cachedPointOut->hasGeologicalFieldSample = false;
        cachedPointOut->geologicalStackWeight = 0.0f;
    }
    if (regionalWeights.isFallback && !worldContext.hasGeologicalStackRecipeOverride) {
        return {};
    }
    const core::Vector3Double unitDirection = detail::sanitizeUnitDirectionVector(surfaceDirectionUnit);
    const double safeFilter = detail::sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double safeBudget = detail::sanitizeClampedUnitDouble(clampedDetailBudget);
    const double baseElevation = detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double threeDimensionalGate = detail::evaluateThreeDimensionalFilterGate(safeFilter);
    double reliefSum = 0.0;
    float amplitudeSum = 0.0f;
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        if (identifier == ArchetypeIdentifier::Fallback) {
            continue;
        }
        const float weight = regionalWeights.weights[archetypeIdentifierIndex(identifier)];
        if (!(weight > 0.0f)) {
            continue;
        }
        float channelAmplitude = 0.0f;
        ArchetypeCachedPointSample* channelCache =
            (cachedPointOut != nullptr && identifier == regionalWeights.primaryIdentifier) ? cachedPointOut : nullptr;
        const double channelRelief =
            evaluateSingleArchetypeMacroReliefMeters(identifier, unitDirection, worldContext, safeBudget, safeFilter,
                                                     channelAmplitude, channelCache, multiscaleContext);
        reliefSum += static_cast<double>(weight) * channelRelief;
        amplitudeSum += weight * channelAmplitude;
    }
    static_cast<void>(stratigraphyState);
    static_cast<void>(applyBandBGeologicalProjection);
    const double depositedMeters = detail::sanitizeNonNegativeDouble(worldContext.liveDepositedThicknessMeters);
    const double preservedImpactBasinDeltaMeters =
        multiscaleContext != nullptr ? detail::evaluatePreservedImpactBasinElevationDeltaMeters(
                                           multiscaleContext->regional.preservedImpactBasinWeight,
                                           multiscaleContext->regional.preservedImpactBasinRadiusMeters,
                                           multiscaleContext->regional.preservedImpactBasinRadialNormalized)
                                     : 0.0;
    const double solidBedElevationMeters =
        baseElevation + reliefSum + depositedMeters + preservedImpactBasinDeltaMeters;
    float threeDimensionalDetailAmplitudeMeters = std::max(0.0f, amplitudeSum);
    if (threeDimensionalGate > 0.0) {
        const ResolvedGeologicalStackRecipe resolved =
            resolveArchetypeGeologicalStackRecipe(regionalWeights.primaryIdentifier, worldContext, regionalWeights);
        if (resolved.active && resolved.activeWeight > 1.0e-5f) {
            const double stackOverhangAmplitudeMeters =
                (detail::sanitizeNonNegativeDouble(resolved.recipe.hardLedgeProtrusionMeters) +
                 detail::sanitizeNonNegativeDouble(resolved.recipe.softLayerRecessDepthMeters) +
                 detail::sanitizeNonNegativeDouble(resolved.recipe.precipitateTerraceLipOverhangMeters)) *
                threeDimensionalGate * static_cast<double>(resolved.activeWeight);
            threeDimensionalDetailAmplitudeMeters = std::max(
                threeDimensionalDetailAmplitudeMeters, static_cast<float>(std::max(0.0, stackOverhangAmplitudeMeters)));
            if (cachedPointOut != nullptr) {
                cachedPointOut->hasGeologicalFieldSample = true;
                cachedPointOut->geologicalStackWeight = resolved.activeWeight;
                cachedPointOut->geologicalColumnMacroCoupling = detail::extractGeologicalColumnMacroCoupling(
                    *cachedPointOut, solidBedElevationMeters, baseElevation);
            }
        }
    } else if (cachedPointOut != nullptr) {
        const float activeWeight = resolveArchetypeGeologicalStackActiveWeight(regionalWeights.primaryIdentifier,
                                                                               worldContext, regionalWeights);
        if (activeWeight > 1.0e-5f) {
            cachedPointOut->hasGeologicalFieldSample = true;
            cachedPointOut->geologicalStackWeight = activeWeight;
            cachedPointOut->geologicalColumnMacroCoupling =
                detail::extractGeologicalColumnMacroCoupling(*cachedPointOut, solidBedElevationMeters, baseElevation);
        }
    }
    return ArchetypeLandCornerElevationSample{
        .solidBedElevationMeters = solidBedElevationMeters,
        .threeDimensionalDetailAmplitudeMeters = std::max(0.0f, threeDimensionalDetailAmplitudeMeters),
        .valid = true,
    };
}

} // namespace derivean::engine::terrainArchetypes
