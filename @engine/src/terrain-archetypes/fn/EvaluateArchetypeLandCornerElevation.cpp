// Cohesive archetype land-corner macro elevation dispatcher (255 lines): evaluates weighted regional archetype
// relief channels and extracts coupled GeologicalColumnMacroCoupling metadata for Band A/B consumers.
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/RegionalArchetypeCompositionTable.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
#include "terrain-archetypes/fn/InternalBolideTileCraterCache.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
#include "terrain-archetypes/fn/InternalMoltenCrustSlabField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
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
    ArchetypeCachedPointSample* cachedPointOut, const PreparedBolideTileCraterList* preparedBolideCraters) noexcept {
    detailAmplitudeOut = 0.0f;
    const double planetRadiusMeters = detail::resolveSafePlanetRadiusMeters(worldContext);
    const core::Vector3Double surfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);
    const double threeDimensionalGate = detail::evaluateThreeDimensionalFilterGate(safeFilterWidthMeters);
    const RegionalArchetypeComposition& composition = lookupRegionalArchetypeComposition(identifier);
    const double landNyquist = composition.threeDimensionalNyquistWavelengthMeters > 0.0
                                   ? detail::evaluateWavelengthNyquistWeight(
                                         composition.threeDimensionalNyquistWavelengthMeters, safeFilterWidthMeters)
                                   : (1.0 - detail::evaluateHermiteSmoothStep(1.2, 5.5, safeFilterWidthMeters));
    const double landDetailScale =
        composition.threeDimensionalMacroAmplitudeMeters * landNyquist * threeDimensionalGate;
    switch (identifier) {
    case ArchetypeIdentifier::Fallback:
        return 0.0;
    case ArchetypeIdentifier::MoltenSilicateOcean: {
        const double nyquist =
            1.0 - detail::evaluateHermiteSmoothStep(moltenCrustReliefFilterFadeStartMeters,
                                                    moltenCrustReliefFilterFadeEndMeters, safeFilterWidthMeters);
        const double temperature =
            detail::sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, silicateSolidusTemperatureKelvin);
        const double liquid = detail::sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction);
        return detail::evaluateMoltenCrustSlabFieldSample(surfaceMeters, planetRadiusMeters, worldContext.planetSeed,
                                                          temperature, liquid,
                                                          std::clamp(clampedDetailBudget * nyquist, 0.0, 1.0))
            .reliefMeters;
    }
    case ArchetypeIdentifier::LiquidWaterOcean: {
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
                                                               frames, axisWeights);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        const double baseElevation = detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
        const double cliffGate = detail::evaluateHermiteSmoothStep(baseElevation - 56.0, baseElevation + 220.0,
                                                                   baseElevation + point.reliefMeters);
        detailAmplitudeOut = static_cast<float>(landDetailScale * cliffGate);
        return point.reliefMeters;
    }
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x5354524154494631ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x5354524154494632ULL);
        const auto point =
            detail::evaluateStratifiedIncisionPoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        const double canyonDepth = std::max(0.0, point.caprockElevationOffsetMeters - point.reliefMeters);
        const double cliffGate = detail::evaluateHermiteSmoothStep(8.0, 22.0, canyonDepth) *
                                 (1.0 - detail::evaluateHermiteSmoothStep(530.0, 560.0, canyonDepth));
        detailAmplitudeOut = static_cast<float>(landDetailScale * cliffGate);
        return point.reliefMeters;
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x474C414349414C31ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x474C414349414C32ULL);
        const auto point =
            detail::evaluateGlacialCryospherePoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        const double featureGate = std::max(detail::evaluateHermiteSmoothStep(0.10, 0.42, point.crevasseDepthFraction),
                                            detail::evaluateHermiteSmoothStep(0.28, 0.68, point.nunatakExposure));
        detailAmplitudeOut = static_cast<float>(landDetailScale * featureGate);
        return point.reliefMeters;
    }
    case ArchetypeIdentifier::JointedArenitePillarField: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4152454E49544531ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4152454E49544532ULL);
        const auto point =
            detail::evaluateJointedArenitePoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        const double shaftGate = detail::evaluateHermiteSmoothStep(9.0, 18.0, point.heightAboveChasmFloorMeters) *
                                 (1.0 - 0.90 * point.pillarSummitMask);
        detailAmplitudeOut = static_cast<float>(landDetailScale * shaftGate);
        return point.reliefMeters;
    }
    case ArchetypeIdentifier::CarbonateCascadeTerrace: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4341534341444531ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4341534341444532ULL);
        const auto point =
            detail::evaluateCarbonateCascadePoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        const double curtainGate = detail::evaluateHermiteSmoothStep(0.18, 0.72, point.damCurtainWallMask) *
                                   point.corridorInteriorMask *
                                   (1.0 - detail::evaluateHermiteSmoothStep(0.05, 0.30, point.poolWaterMask));
        detailAmplitudeOut = static_cast<float>(landDetailScale * curtainGate);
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
        const double streamExclusion = 1.0 - detail::evaluateHermiteSmoothStep(0.02, 0.25, point.streamWaterMask);
        const double bankGate =
            streamExclusion * std::max(detail::evaluateHermiteSmoothStep(0.14, 0.56, point.cutBankWallMask),
                                       detail::evaluateHermiteSmoothStep(0.12, 0.56, point.moundSlumpMask));
        detailAmplitudeOut = static_cast<float>(landDetailScale * bankGate);
        return point.reliefMeters;
    }
    case ArchetypeIdentifier::BolideImpactField: {
        const auto& frames =
            detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ detail::bolideImpactFrameSeedSalt);
        const auto point =
            (preparedBolideCraters != nullptr && preparedBolideCraters->valid)
                ? detail::evaluateBolideImpactPointPrepared(unitDirection, worldContext, safeFilterWidthMeters, frames,
                                                            *preparedBolideCraters)
                : detail::evaluateBolideImpactPoint(unitDirection, worldContext, safeFilterWidthMeters, frames);
        storeCachedPointSample(cachedPointOut, identifier, safeFilterWidthMeters, point);
        const double scarpGate =
            std::max({detail::evaluateHermiteSmoothStep(0.24, 0.72, point.rimScarpMask),
                      detail::evaluateHermiteSmoothStep(0.22, 0.68, point.centralUpliftMask),
                      0.65 * detail::evaluateHermiteSmoothStep(0.45, 0.85, point.radialRidgeCrestMask)}) *
            (1.0 - 0.85 * point.craterFloorMask);
        detailAmplitudeOut = static_cast<float>(landDetailScale * scarpGate);
        return point.reliefMeters;
    }
    }
    return 0.0;
}

} // namespace

void prepareBolideTileCraterList(const core::Vector3Double& tileCenterUnit, double tileBoundingRadiusMeters,
                                 double planetRadiusMeters, double minimumFilterWidthMeters, std::uint64_t planetSeed,
                                 PreparedBolideTileCraterList& listOut) noexcept {
    const auto& frames = detail::buildGlobalIcosahedralAxisFrames(planetSeed ^ detail::bolideImpactFrameSeedSalt);
    detail::prepareBolideTileCraterListInternal(tileCenterUnit, tileBoundingRadiusMeters, planetRadiusMeters,
                                                minimumFilterWidthMeters, planetSeed, frames, listOut);
}

ArchetypeLandCornerElevationSample evaluateArchetypeLandCornerElevationSample(
    const core::Vector3Double& surfaceDirectionUnit, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, double clampedDetailBudget, double horizontalFilterWidthMeters,
    ArchetypeCachedPointSample* cachedPointOut, const PreparedBolideTileCraterList* preparedBolideCraters,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState,
    bool applyBandBGeologicalProjection) noexcept {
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
    ArchetypeCachedPointSample localMacroPointSample{};
    ArchetypeCachedPointSample* primaryPointSink = cachedPointOut != nullptr ? cachedPointOut : &localMacroPointSample;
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
            (identifier == regionalWeights.primaryIdentifier) ? primaryPointSink : nullptr;
        const double channelRelief =
            evaluateSingleArchetypeMacroReliefMeters(identifier, unitDirection, worldContext, safeBudget, safeFilter,
                                                     channelAmplitude, channelCache, preparedBolideCraters);
        reliefSum += static_cast<double>(weight) * channelRelief;
        amplitudeSum += weight * channelAmplitude;
    }
    static_cast<void>(stratigraphyState);
    static_cast<void>(applyBandBGeologicalProjection);
    const double depositedMeters = detail::sanitizeNonNegativeDouble(worldContext.liveDepositedThicknessMeters);
    const double solidBedElevationMeters = baseElevation + reliefSum + depositedMeters;
    float threeDimensionalDetailAmplitudeMeters = std::max(0.0f, amplitudeSum);
    const ResolvedGeologicalStackRecipe resolved =
        resolveArchetypeGeologicalStackRecipe(regionalWeights.primaryIdentifier, worldContext, regionalWeights);
    if (resolved.active && resolved.activeWeight > 1.0e-5f) {
        const GeologicalColumnMacroCoupling macroCoupling =
            detail::extractGeologicalColumnMacroCoupling(*primaryPointSink, solidBedElevationMeters, baseElevation);
        const double stackOverhangAmplitudeMeters =
            (detail::sanitizeNonNegativeDouble(resolved.recipe.hardLedgeProtrusionMeters) +
             detail::sanitizeNonNegativeDouble(resolved.recipe.softLayerRecessDepthMeters) +
             detail::sanitizeNonNegativeDouble(resolved.recipe.precipitateTerraceLipOverhangMeters)) *
            detail::evaluateThreeDimensionalFilterGate(safeFilter) * static_cast<double>(resolved.activeWeight);
        threeDimensionalDetailAmplitudeMeters = std::max(
            threeDimensionalDetailAmplitudeMeters, static_cast<float>(std::max(0.0, stackOverhangAmplitudeMeters)));
        if (cachedPointOut != nullptr) {
            cachedPointOut->hasGeologicalFieldSample = true;
            cachedPointOut->geologicalStackWeight = resolved.activeWeight;
            cachedPointOut->geologicalColumnMacroCoupling = macroCoupling;
        }
    }
    return ArchetypeLandCornerElevationSample{
        .solidBedElevationMeters = solidBedElevationMeters,
        .threeDimensionalDetailAmplitudeMeters = std::max(0.0f, threeDimensionalDetailAmplitudeMeters),
        .valid = true,
    };
}

} // namespace derivean::engine::terrainArchetypes
