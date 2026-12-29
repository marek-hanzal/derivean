#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeDetail.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeMatter.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereDetail.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereMatter.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteDetail.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteMatter.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicSurfaceMatter.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionMatter.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <numbers>

namespace derivean::engine::terrainArchetypes {

double evaluateArchetypeThreeDimensionalSignedDistanceDelta(const core::Vector3Double& queryWorldPositionMeters,
                                                            double queryElevationMeters,
                                                            double macroSurfaceElevationMeters,
                                                            const WorldArchetypeContext& worldContext,
                                                            const RegionalArchetypeWeights& regionalWeights,
                                                            double horizontalFilterWidthMeters) noexcept {
    if (regionalWeights.isFallback) {
        return 0.0;
    }
    switch (regionalWeights.primaryIdentifier) {
    case ArchetypeIdentifier::Fallback:
    case ArchetypeIdentifier::MoltenSilicateOcean:
    case ArchetypeIdentifier::LiquidWaterOcean:
        return 0.0;
    case ArchetypeIdentifier::OrogenicFoldBelt: {
        const double orogenicWeight = static_cast<double>(
            regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::OrogenicFoldBelt)]);
        return orogenicWeight *
               detail::evaluateOrogenicThreeDimensionalSignedDistanceDelta(
                   queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters, worldContext,
                   horizontalFilterWidthMeters);
    }
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        const double stratifiedWeight = static_cast<double>(
            regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::StratifiedFluvialIncision)]);
        return stratifiedWeight *
               detail::evaluateStratifiedIncisionThreeDimensionalSignedDistanceDelta(
                   queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters, worldContext,
                   horizontalFilterWidthMeters);
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        const double glacialWeight = static_cast<double>(
            regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::GlacialCryosphereTrough)]);
        return glacialWeight *
               detail::evaluateGlacialCryosphereThreeDimensionalSignedDistanceDelta(
                   queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters, worldContext,
                   horizontalFilterWidthMeters);
    }
    case ArchetypeIdentifier::JointedArenitePillarField: {
        const double jointedAreniteWeight = static_cast<double>(
            regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::JointedArenitePillarField)]);
        return jointedAreniteWeight *
               detail::evaluateJointedAreniteThreeDimensionalSignedDistanceDelta(
                   queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters, worldContext,
                   horizontalFilterWidthMeters);
    }
    case ArchetypeIdentifier::CarbonateCascadeTerrace: {
        const double carbonateCascadeWeight = static_cast<double>(
            regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::CarbonateCascadeTerrace)]);
        return carbonateCascadeWeight *
               detail::evaluateCarbonateCascadeThreeDimensionalSignedDistanceDelta(
                   queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters, worldContext,
                   horizontalFilterWidthMeters);
    }
    }
    return 0.0;
}

ArchetypeThreeDimensionalDetailSample evaluateArchetypeThreeDimensionalSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const core::Vector3Double& outwardUnitNormalWorld, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters) noexcept {
    static_cast<void>(macroSurfaceElevationMeters);
    static_cast<void>(outwardUnitNormalWorld);

    ArchetypeThreeDimensionalDetailSample sample{};
    if (regionalWeights.isFallback) {
        return sample;
    }
    switch (regionalWeights.primaryIdentifier) {
    case ArchetypeIdentifier::Fallback:
    case ArchetypeIdentifier::MoltenSilicateOcean:
    case ArchetypeIdentifier::LiquidWaterOcean:
        return sample;
    case ArchetypeIdentifier::OrogenicFoldBelt: {
        const core::Vector3Double unitDirection = detail::sanitizeUnitDirectionVector(
            core::finitePosition(queryWorldPositionMeters) && core::computeVectorLength(queryWorldPositionMeters) > 1.0
                ? queryWorldPositionMeters
                : worldContext.unitDirection);
        const auto frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed);
        const auto axisWeights =
            detail::computeOrogenicAxisWeights(unitDirection, worldContext.tectonicStrikeWorldUnit, frames);
        const detail::OrogenicReliefPointSample pointSample = detail::evaluateOrogenicReliefPoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, frames, axisWeights);

        const auto rotationBasis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed);
        const double dippingCoordinate =
            queryElevationMeters + 0.36 * core::computeDotProduct(queryWorldPositionMeters, rotationBasis[0U]) -
            0.18 * core::computeDotProduct(queryWorldPositionMeters, rotationBasis[2U]);
        const double localFoliation =
            std::clamp(0.65 * pointSample.foliationPhase +
                           0.35 * (0.5 + 0.5 * std::sin(2.0 * std::numbers::pi * (dippingCoordinate / 15.0))),
                       0.0, 1.0);
        const detail::OrogenicSurfaceMatterResult matter = detail::evaluateOrogenicSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample.talusApronWeight,
            pointSample.cirqueBowlWeight, localFoliation, worldContext);
        sample.hasMaterialOverride = true;
        sample.linearAlbedoRgb = matter.linearAlbedoRgb;
        sample.roughness = matter.roughness;
        sample.wetnessFraction = 0.0f;
        sample.snowIceCoverFraction = matter.snowIceCoverFraction;
        sample.stratigraphicBandPhase = matter.stratigraphicBandPhase;
        sample.primaryMatterClass = matter.primaryMatterClass;
        sample.secondaryMatterClass = matter.secondaryMatterClass;
        sample.secondaryMatterBlend = matter.secondaryMatterBlend;
        return sample;
    }
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        const core::Vector3Double unitDirection = detail::sanitizeUnitDirectionVector(
            core::finitePosition(queryWorldPositionMeters) && core::computeVectorLength(queryWorldPositionMeters) > 1.0
                ? queryWorldPositionMeters
                : worldContext.unitDirection);
        const auto basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x5354524154494631ULL);
        const auto frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x5354524154494632ULL);
        const detail::StratifiedIncisionPointSample pointSample = detail::evaluateStratifiedIncisionPoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        const detail::StratifiedIncisionMatterResult matter = detail::evaluateStratifiedIncisionSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine,
            pointSample.caprockElevationOffsetMeters, pointSample.trunkNormalizedCoordinate, worldContext);
        sample.hasMaterialOverride = true;
        sample.linearAlbedoRgb = matter.linearAlbedoRgb;
        sample.roughness = matter.roughness;
        sample.wetnessFraction = matter.wetnessFraction;
        sample.snowIceCoverFraction = 0.0f;
        sample.stratigraphicBandPhase = matter.stratigraphicBandPhase;
        sample.primaryMatterClass = matter.primaryMatterClass;
        sample.secondaryMatterClass = matter.secondaryMatterClass;
        sample.secondaryMatterBlend = matter.secondaryMatterBlend;
        return sample;
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        const core::Vector3Double unitDirection = detail::sanitizeUnitDirectionVector(
            core::finitePosition(queryWorldPositionMeters) && core::computeVectorLength(queryWorldPositionMeters) > 1.0
                ? queryWorldPositionMeters
                : worldContext.unitDirection);
        const auto basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x474C414349414C31ULL);
        const auto frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x474C414349414C32ULL);
        const detail::GlacialCryospherePointSample pointSample = detail::evaluateGlacialCryospherePoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        const detail::GlacialCryosphereMatterResult matter = detail::evaluateGlacialCryosphereSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
        sample.hasMaterialOverride = true;
        sample.linearAlbedoRgb = matter.linearAlbedoRgb;
        sample.roughness = matter.roughness;
        sample.wetnessFraction = 0.0f;
        sample.snowIceCoverFraction = matter.snowIceCoverFraction;
        sample.stratigraphicBandPhase = matter.stratigraphicBandPhase;
        sample.primaryMatterClass = matter.primaryMatterClass;
        sample.secondaryMatterClass = matter.secondaryMatterClass;
        sample.secondaryMatterBlend = matter.secondaryMatterBlend;
        return sample;
    }
    case ArchetypeIdentifier::JointedArenitePillarField: {
        const core::Vector3Double unitDirection = detail::sanitizeUnitDirectionVector(
            core::finitePosition(queryWorldPositionMeters) && core::computeVectorLength(queryWorldPositionMeters) > 1.0
                ? queryWorldPositionMeters
                : worldContext.unitDirection);
        const auto basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4152454E49544531ULL);
        const auto frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4152454E49544532ULL);
        const detail::JointedArenitePointSample pointSample = detail::evaluateJointedArenitePoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        const detail::JointedAreniteMatterResult matter = detail::evaluateJointedAreniteSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
        sample.hasMaterialOverride = true;
        sample.linearAlbedoRgb = matter.linearAlbedoRgb;
        sample.roughness = matter.roughness;
        sample.wetnessFraction = matter.wetnessFraction;
        sample.snowIceCoverFraction = 0.0f;
        sample.stratigraphicBandPhase = matter.stratigraphicBandPhase;
        sample.primaryMatterClass = matter.primaryMatterClass;
        sample.secondaryMatterClass = matter.secondaryMatterClass;
        sample.secondaryMatterBlend = matter.secondaryMatterBlend;
        return sample;
    }
    case ArchetypeIdentifier::CarbonateCascadeTerrace: {
        const core::Vector3Double unitDirection = detail::sanitizeUnitDirectionVector(
            core::finitePosition(queryWorldPositionMeters) && core::computeVectorLength(queryWorldPositionMeters) > 1.0
                ? queryWorldPositionMeters
                : worldContext.unitDirection);
        const auto basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4341534341444531ULL);
        const auto frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4341534341444532ULL);
        const detail::CarbonateCascadePointSample pointSample = detail::evaluateCarbonateCascadePoint(
            unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);
        const detail::CarbonateCascadeMatterResult matter = detail::evaluateCarbonateCascadeSurfaceMatter(
            queryWorldPositionMeters, queryElevationMeters, upwardNormalCosine, pointSample, worldContext);
        sample.hasMaterialOverride = true;
        sample.linearAlbedoRgb = matter.linearAlbedoRgb;
        sample.roughness = matter.roughness;
        sample.wetnessFraction = matter.wetnessFraction;
        sample.snowIceCoverFraction = 0.0f;
        sample.stratigraphicBandPhase = matter.stratigraphicBandPhase;
        sample.primaryMatterClass = matter.primaryMatterClass;
        sample.secondaryMatterClass = matter.secondaryMatterClass;
        sample.secondaryMatterBlend = matter.secondaryMatterBlend;
        return sample;
    }
    }
    return sample;
}

} // namespace derivean::engine::terrainArchetypes
