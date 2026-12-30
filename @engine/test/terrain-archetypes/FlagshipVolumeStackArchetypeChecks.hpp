#pragma once

#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"
#include "terrain-archetypes/fn/InternalGeologicalBandBProjection.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/fn/WarpStratigraphicSpace3D.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::engine::test::detail {

[[nodiscard]] inline terrainArchetypes::RegionalArchetypeWeights makeSingleArchetypeWeight(
    terrainArchetypes::ArchetypeIdentifier identifier) noexcept {
    terrainArchetypes::RegionalArchetypeWeights weights{
        identifier, {}, identifier == terrainArchetypes::ArchetypeIdentifier::Fallback, {}};
    weights.weights[terrainArchetypes::archetypeIdentifierIndex(identifier)] = 1.0f;
    return weights;
}

[[nodiscard]] inline terrainArchetypes::WorldArchetypeContext makeFlagshipWorldContext(
    terrainArchetypes::ArchetypeIdentifier identifier) noexcept {
    using namespace terrainArchetypes;
    WorldArchetypeContext context{};
    context.unitDirection = core::normalizeVector({0.60, 0.48, 0.64});
    context.planetRadiusMeters = defaultPlanetRadiusMeters;
    context.tectonicStrikeWorldUnit = core::normalizeVector({-0.52, 0.30, 0.80});
    context.lithosphereFabricStrength = 0.72;
    context.prevailingWindWorldVectorMetersPerSecond = {7.5, 0.0, -2.5};
    context.planetSeed = 202604ULL;
    context.crustalTotalThicknessMeters = 36'000.0;
    context.felsicFraction = 0.70;
    context.basaltFraction = 0.30;
    context.sedimentLithificationFraction = 0.88;
    context.runoffDischargeCubicMetersPerSecond = 55.0;
    if (identifier == ArchetypeIdentifier::OrogenicFoldBelt) {
        context.elevationMeters = context.solidSeabedElevationMeters = 1'850.0;
        context.crustalTotalThicknessMeters = 46'000.0;
        context.felsicFraction = 0.76;
        context.basaltFraction = 0.24;
        context.surfaceTemperatureKelvin = 276.2;
        context.brittleDamage = 0.48;
        context.localSlopeGradient = 0.16;
        context.glacialErosionDepthMeters = 360.0;
        context.soilThicknessMeters = 0.25;
        context.vegetationCarbonKilogramsPerSquareMeter = 0.70;
    } else if (identifier == ArchetypeIdentifier::StratifiedFluvialIncision) {
        context.elevationMeters = context.solidSeabedElevationMeters = 600.0;
        context.surfaceTemperatureKelvin = 296.0;
        context.brittleDamage = 0.08;
        context.localSlopeGradient = 0.01;
        context.coarseSiliciclasticThicknessMeters = 165.0;
        context.fineSiliciclasticThicknessMeters = 135.0;
        context.carbonateThicknessMeters = 95.0;
        context.budykoAridityIndex = 2.4;
        context.runoffDischargeCubicMetersPerSecond = 85.0;
    } else {
        context.elevationMeters = context.solidSeabedElevationMeters = 420.0;
        context.surfaceTemperatureKelvin = 286.0;
        context.brittleDamage = 0.18;
        context.localSlopeGradient = 0.04;
        context.coarseSiliciclasticThicknessMeters = 165.0;
        context.fineSiliciclasticThicknessMeters = 28.0;
        context.carbonateThicknessMeters = 10.0;
        context.soilThicknessMeters = 0.45;
        context.vegetationCarbonKilogramsPerSquareMeter = 0.55;
        context.budykoAridityIndex = 0.95;
    }
    context.worldPositionMeters =
        core::scaleVector(context.unitDirection, context.planetRadiusMeters + context.elevationMeters);
    return context;
}

[[nodiscard]] inline bool verifyFlagshipMultiValuedSandstoneArchSignedDistance(
    const terrainArchetypes::WorldArchetypeContext& pillarContext,
    const terrainArchetypes::GeologicalStackRecipe& pillarRecipe) noexcept {
    using namespace terrainArchetypes;
    const OwnedGeologicalColumnStack ownedColumn = prepareGeologicalColumnStack(pillarContext);
    const PreparedGeologicalColumnStack& column = ownedColumn.columnStack;
    const core::Vector3Double cliffNormal = core::normalizeVector(
        core::addVectors(core::scaleVector(column.radialUpUnit, 0.25), core::scaleVector(column.dipAxisUnit, 0.97)));
    const ArchetypeLodContext fineLevelOfDetail{0U, 16.0, 0.0, 0.5, 0.05};
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(pillarContext.unitDirection, eastTangent, northTangent);
    const double inverseRadius = 1.0 / pillarContext.planetRadiusMeters;

    for (int northOffset = -120; northOffset <= 120; northOffset += 12) {
        for (int eastOffset = -120; eastOffset <= 120; eastOffset += 12) {
            const core::Vector3Double probeDirection = core::normalizeVector(core::addVectors(
                pillarContext.unitDirection,
                core::addVectors(core::scaleVector(eastTangent, static_cast<double>(eastOffset) * inverseRadius),
                                 core::scaleVector(northTangent, static_cast<double>(northOffset) * inverseRadius))));
            bool sawBasalSolid = false;
            bool sawOpenArchAir = false;
            bool sawSolidLintel = false;
            for (int heightStep = 2; heightStep <= 74; heightStep += 2) {
                const double localHeightMeters = static_cast<double>(heightStep);
                const core::Vector3Double queryWorld =
                    core::scaleVector(probeDirection, pillarContext.planetRadiusMeters + pillarContext.elevationMeters +
                                                          localHeightMeters);
                const double signedDistanceMeters = evaluateGeologicalVolumeStackSignedDistanceMeters(
                    queryWorld, (localHeightMeters - 62.0) * 0.25, cliffNormal, column, pillarRecipe,
                    fineLevelOfDetail);
                if (!sawBasalSolid && signedDistanceMeters < -0.5) {
                    sawBasalSolid = true;
                } else if (sawBasalSolid && !sawOpenArchAir && signedDistanceMeters > 0.5) {
                    sawOpenArchAir = true;
                } else if (sawOpenArchAir && !sawSolidLintel && signedDistanceMeters < -0.5) {
                    sawSolidLintel = true;
                } else if (sawSolidLintel && signedDistanceMeters > 0.5) {
                    return true;
                }
            }
        }
    }
    return false;
}

[[nodiscard]] inline bool verifyFlagshipArchetypeVolumeStackMigration(core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;
    const WorldArchetypeContext referenceContext = makeFlagshipWorldContext(ArchetypeIdentifier::OrogenicFoldBelt);
    for (const ArchetypeIdentifier nonSolidLand :
         {ArchetypeIdentifier::Fallback, ArchetypeIdentifier::MoltenSilicateOcean,
          ArchetypeIdentifier::LiquidWaterOcean}) {
        if (resolveArchetypeGeologicalStackRecipe(nonSolidLand, referenceContext,
                                                  makeSingleArchetypeWeight(nonSolidLand))
                .active) {
            return false;
        }
    }

    double orogenicDipAngleDegrees = 0.0;
    std::uint32_t canyonSedimentaryHorizonCount = 0U;
    double canyonConservedSedimentMeters = 0.0;
    double maximumFlagshipSeamErrorMeters = 0.0;
    bool sandstoneFlyThroughArchVerified = false;

    for (const ArchetypeIdentifier identifier :
         {ArchetypeIdentifier::OrogenicFoldBelt, ArchetypeIdentifier::StratifiedFluvialIncision,
          ArchetypeIdentifier::JointedArenitePillarField}) {
        const WorldArchetypeContext baseContext = makeFlagshipWorldContext(identifier);
        const RegionalArchetypeWeights weights = makeSingleArchetypeWeight(identifier);
        const ResolvedGeologicalStackRecipe resolved =
            resolveArchetypeGeologicalStackRecipe(identifier, baseContext, weights);
        if (!resolved.active || !(resolved.activeWeight > 0.99f)) {
            return false;
        }
        const OwnedGeologicalColumnStack ownedColumn = prepareGeologicalColumnStack(baseContext);
        const PreparedGeologicalColumnStack& column = ownedColumn.columnStack;
        if (identifier == ArchetypeIdentifier::StratifiedFluvialIncision) {
            for (std::uint32_t index = 0U; index + 1U < ownedColumn.horizonProfile.horizonCount; ++index) {
                ++canyonSedimentaryHorizonCount;
                canyonConservedSedimentMeters += ownedColumn.horizonProfile.horizons[index].thicknessMeters;
            }
            if (canyonSedimentaryHorizonCount < 6U || canyonSedimentaryHorizonCount > 10U ||
                std::abs(canyonConservedSedimentMeters - 395.0) > 1.0e-5) {
                return false;
            }
        } else if (identifier == ArchetypeIdentifier::OrogenicFoldBelt) {
            const StratigraphicWarpSample warp =
                warpStratigraphicSpace3D(baseContext.worldPositionMeters, column, resolved.recipe);
            const double vertical =
                std::abs(core::computeDotProduct(warp.stratigraphicGradientWorld, column.radialUpUnit));
            const double magnitude = core::computeVectorLength(warp.stratigraphicGradientWorld);
            const double horizontal = std::sqrt(std::max(0.0, magnitude * magnitude - vertical * vertical));
            orogenicDipAngleDegrees = std::atan2(horizontal, std::max(vertical, 1.0e-6)) * (180.0 / std::numbers::pi);
            if (ownedColumn.horizonProfile.horizonCount < 12U ||
                !(orogenicDipAngleDegrees >= 30.0 && orogenicDipAngleDegrees <= 85.0)) {
                return false;
            }
        } else {
            sandstoneFlyThroughArchVerified =
                verifyFlagshipMultiValuedSandstoneArchSignedDistance(baseContext, resolved.recipe);
            if (!sandstoneFlyThroughArchVerified || ownedColumn.horizonProfile.horizonCount < 5U) {
                return false;
            }
        }

        core::Vector3Double eastTangent{};
        core::Vector3Double northTangent{};
        core::computeLocalEastNorthTangents(baseContext.unitDirection, eastTangent, northTangent);
        constexpr std::size_t probeCount = 24U;
        std::vector<double> singleElevations(probeCount);
        std::vector<double> parallelElevations(probeCount);
        const auto evaluateProbe = [&](std::size_t index) noexcept -> double {
            WorldArchetypeContext local = baseContext;
            const double offsetMeters = static_cast<double>(index) * 18.0 - 216.0;
            local.unitDirection = core::normalizeVector(
                core::addVectors(baseContext.unitDirection,
                                 core::scaleVector(eastTangent, offsetMeters / baseContext.planetRadiusMeters)));
            local.worldPositionMeters =
                core::scaleVector(local.unitDirection, local.planetRadiusMeters + local.elevationMeters);
            const auto bandB =
                evaluateArchetypeLandCornerElevationSample(local.unitDirection, local, weights, 1.0, 2.0);
            if (index == 12U) {
                const auto rawBase = evaluateArchetypeLandCornerElevationSample(
                    local.unitDirection, local, weights, 1.0, 2.0, nullptr, nullptr, nullptr, false);
                const OwnedGeologicalColumnStack localOwned = prepareGeologicalColumnStack(local);
                const PreparedGeologicalColumnStack& localColumn = localOwned.columnStack;
                const double cosineSlope = 1.0 / std::sqrt(1.0 + local.localSlopeGradient * local.localSlopeGradient);
                const core::Vector3Double macroNormal = core::normalizeVector(core::addVectors(
                    core::scaleVector(localColumn.radialUpUnit, cosineSlope),
                    core::scaleVector(localColumn.dipAxisUnit, local.localSlopeGradient * cosineSlope)));
                const core::Vector3Double surfaceWorld =
                    core::scaleVector(local.unitDirection, local.planetRadiusMeters + rawBase.solidBedElevationMeters);
                const GeologicalFieldSample projected =
                    evaluateGeologicalSurfaceProjection(surfaceWorld, macroNormal, localColumn, resolved.recipe,
                                                        terrainArchetypes::detail::makeBandBGeologicalLodContext(2.0));
                const double expected =
                    rawBase.solidBedElevationMeters - projected.signedDistanceMeters / std::max(cosineSlope, 0.35);
                maximumFlagshipSeamErrorMeters =
                    std::max(maximumFlagshipSeamErrorMeters, std::abs(bandB.solidBedElevationMeters - expected));
            }
            return bandB.solidBedElevationMeters;
        };
        for (std::size_t index = 0U; index < probeCount; ++index) {
            singleElevations[index] = evaluateProbe(index);
        }
        fourThreadQueue.runBatch(probeCount, [&](std::size_t index) {
            parallelElevations[index] = evaluateProbe(index);
        });
        for (std::size_t index = 0U; index < probeCount; ++index) {
            if (std::bit_cast<std::uint64_t>(singleElevations[index]) !=
                std::bit_cast<std::uint64_t>(parallelElevations[index])) {
                return false;
            }
        }
    }

    std::fprintf(stdout,
                 "[INFO] FlagshipVolumeStack (#602): orogenicDip=%.1f deg canyonHorizons=%u (%.1f m conserved) "
                 "pillarArch3D=%d bandABMaxErr=%.5f m (1T==4T)\n",
                 orogenicDipAngleDegrees, canyonSedimentaryHorizonCount, canyonConservedSedimentMeters,
                 sandstoneFlyThroughArchVerified ? 1 : 0, maximumFlagshipSeamErrorMeters);
    return maximumFlagshipSeamErrorMeters < 1.0e-3;
}

} // namespace derivean::engine::test::detail
