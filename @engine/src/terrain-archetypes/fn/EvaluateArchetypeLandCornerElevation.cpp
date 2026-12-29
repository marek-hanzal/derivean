#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
#include "terrain-archetypes/fn/InternalMoltenCrustSlabField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes {
namespace {

[[nodiscard]] double evaluateSingleArchetypeMacroReliefMeters(ArchetypeIdentifier identifier,
                                                              const core::Vector3Double& unitDirection,
                                                              const WorldArchetypeContext& worldContext,
                                                              double clampedDetailBudget,
                                                              double safeFilterWidthMeters,
                                                              float& detailAmplitudeOut) noexcept {
    detailAmplitudeOut = 0.0f;
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const core::Vector3Double surfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);
    switch (identifier) {
    case ArchetypeIdentifier::Fallback:
        return 0.0;
    case ArchetypeIdentifier::MoltenSilicateOcean: {
        const double nyquist = 1.0 - detail::evaluateHermiteSmoothStep(1.25, 6.0, safeFilterWidthMeters);
        const double temperature =
            detail::sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, silicateSolidusTemperatureKelvin);
        const double liquid = detail::sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction);
        return detail::evaluateMoltenCrustSlabFieldSample(
                   surfaceMeters, planetRadiusMeters, worldContext.planetSeed, temperature, liquid,
                   std::clamp(clampedDetailBudget * nyquist, 0.0, 1.0))
            .reliefMeters;
    }
    case ArchetypeIdentifier::LiquidWaterOcean: {
        const double nyquist = 1.0 - detail::evaluateHermiteSmoothStep(1.25, 6.0, safeFilterWidthMeters);
        const double waterDepth = detail::sanitizeNonNegativeDouble(worldContext.waterDepthMeters);
        const double shallowFade =
            1.0 - detail::evaluateHermiteSmoothStep(5.0, seabedMicroReliefFadeDepthMeters, waterDepth);
        const double noise = detail::evaluateSmoothLatticeNoiseSigned(
            surfaceMeters, seabedMicroReliefScaleMeters, worldContext.planetSeed ^ 0x53454142454431ULL);
        return seabedMicroReliefAmplitudeMeters * noise * shallowFade *
               std::clamp(clampedDetailBudget * nyquist, 0.0, 1.0);
    }
    case ArchetypeIdentifier::OrogenicFoldBelt: {
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed);
        const auto axisWeights =
            detail::computeOrogenicAxisWeights(unitDirection, worldContext.tectonicStrikeWorldUnit, frames);
        const double relief =
            detail::evaluateOrogenicReliefPoint(unitDirection, worldContext, safeFilterWidthMeters, frames, axisWeights)
                .reliefMeters *
            clampedDetailBudget;
        const double nyquist = 1.0 - detail::evaluateHermiteSmoothStep(1.2, 5.5, safeFilterWidthMeters);
        const double baseElevation = detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
        const double cliffGate = detail::evaluateHermiteSmoothStep(baseElevation - 56.0, baseElevation + 220.0,
                                                                   baseElevation + relief);
        detailAmplitudeOut = static_cast<float>(3.6 * nyquist * cliffGate * clampedDetailBudget);
        return relief;
    }
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x5354524154494631ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x5354524154494632ULL);
        const double relief =
            detail::evaluateStratifiedIncisionPoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames)
                .reliefMeters *
            clampedDetailBudget;
        detailAmplitudeOut = static_cast<float>(
            3.0 * detail::evaluateWavelengthNyquistWeight(14.0, safeFilterWidthMeters) * clampedDetailBudget);
        return relief;
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x474C414349414C31ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x474C414349414C32ULL);
        const double relief =
            detail::evaluateGlacialCryospherePoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames)
                .reliefMeters *
            clampedDetailBudget;
        detailAmplitudeOut = static_cast<float>(
            2.4 * detail::evaluateWavelengthNyquistWeight(12.0, safeFilterWidthMeters) * clampedDetailBudget);
        return relief;
    }
    case ArchetypeIdentifier::JointedArenitePillarField: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4152454E49544531ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4152454E49544532ULL);
        const double relief =
            detail::evaluateJointedArenitePoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames)
                .reliefMeters *
            clampedDetailBudget;
        detailAmplitudeOut = static_cast<float>(
            2.4 * detail::evaluateWavelengthNyquistWeight(26.0, safeFilterWidthMeters) * clampedDetailBudget);
        return relief;
    }
    case ArchetypeIdentifier::CarbonateCascadeTerrace: {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4341534341444531ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4341534341444532ULL);
        const double relief =
            detail::evaluateCarbonateCascadePoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames)
                .reliefMeters *
            clampedDetailBudget;
        detailAmplitudeOut = static_cast<float>(
            2.0 * detail::evaluateWavelengthNyquistWeight(12.5, safeFilterWidthMeters) * clampedDetailBudget);
        return relief;
    }
    case ArchetypeIdentifier::HumusCanopyFloor: {
        const auto& basis =
            detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ detail::humusCanopyFloorBasisSeedSalt);
        const auto& frames =
            detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ detail::humusCanopyFloorFrameSeedSalt);
        const double relief =
            detail::evaluateHumusCanopyFloorPoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames)
                .reliefMeters *
            clampedDetailBudget;
        detailAmplitudeOut = static_cast<float>(
            1.55 * detail::evaluateWavelengthNyquistWeight(12.5, safeFilterWidthMeters) * clampedDetailBudget);
        return relief;
    }
    }
    return 0.0;
}

} // namespace

ArchetypeLandCornerElevationSample evaluateArchetypeLandCornerElevationSample(
    const core::Vector3Double& surfaceDirectionUnit, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, double clampedDetailBudget,
    double horizontalFilterWidthMeters) noexcept {
    if (regionalWeights.isFallback) {
        return {};
    }
    const core::Vector3Double unitDirection = detail::sanitizeUnitDirectionVector(surfaceDirectionUnit);
    const double safeFilter = detail::sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double safeBudget = detail::sanitizeClampedUnitDouble(clampedDetailBudget);
    const double baseElevation = detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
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
        const double channelRelief = evaluateSingleArchetypeMacroReliefMeters(
            identifier, unitDirection, worldContext, safeBudget, safeFilter, channelAmplitude);
        reliefSum += static_cast<double>(weight) * channelRelief;
        amplitudeSum += weight * channelAmplitude;
    }
    const double depositedMeters = detail::sanitizeNonNegativeDouble(worldContext.liveDepositedThicknessMeters);
    return ArchetypeLandCornerElevationSample{
        .solidBedElevationMeters = baseElevation + reliefSum + depositedMeters,
        .threeDimensionalDetailAmplitudeMeters = std::max(0.0f, amplitudeSum),
        .valid = true,
    };
}

} // namespace derivean::engine::terrainArchetypes
