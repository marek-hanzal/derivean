#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/RemainingVolumeStackArchetypeChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeMicroClutterSandboxChecks.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/EvaluateMicroClutterArchetype.hpp"
#include "terrain-archetypes/fn/InternalDetachedClastField.hpp"
#include "terrain-archetypes/fn/InternalGroundVegetationClutter.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterLattice.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterTileScatter.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyClusteredPowerLawClutterAndShelteredGrass() {
    using namespace terrainArchetypes;
    using namespace surfaceVolumetricTerrain;

    const WorldArchetypeContext screeContext = makeRemainingMigratedContext(ArchetypeIdentifier::BolideImpactField);
    const RegionalArchetypeWeights screeWeights = makeSingleArchetypeWeight(ArchetypeIdentifier::BolideImpactField);
    const ArchetypeLodContext nearLod{0U, 16.0, 18.0, 0.25, 0.04};
    const MicroClutterTileBounds wideTile = makeMicroClutterTestTileBounds(screeContext.unitDirection, 0.0, 0.0, 64.0);
    const ArchetypeVolumeSample bedrockVolume{.linearAlbedoRgb = {0.22f, 0.21f, 0.20f},
                                              .roughness = 0.88f,
                                              .temperatureKelvin = 285.0f,
                                              .primaryMatterClass = volumetricMatterTalusScree,
                                              .isFallbackGrey = false};

    const auto evaluateClastField = [&](double fractureDrive) {
        std::array<std::size_t, 64U> subcellCounts{};
        std::size_t heroCount = 0U, mediumCount = 0U, shardCount = 0U, totalCount = 0U;
        double heroScaleSum = 0.0;
        const terrainArchetypes::detail::MicroClutterGeologicalDrive drive{
            .fractureProximity = fractureDrive,
            .mantleCoverWeight = 0.65 * fractureDrive,
            .talusCoverWeight = 0.65 * fractureDrive,
            .surficialDepositKind = surficialDepositKindTalus,
            .fromVolumeStack = true,
        };
        terrainArchetypes::detail::forEachPlanetFixedClusterAnchorCandidate(
            wideTile, screeContext.planetSeed, terrainArchetypes::detail::microClutterClastStreamSeedSalt,
            microClutterClastLatticeSpacingMeters, microClutterClastClusterHaloMeters,
            [&](const terrainArchetypes::detail::PlanetFixedLatticeCandidate& anchor) -> bool {
                const terrainArchetypes::detail::DetachedClastCandidateProfile profile =
                    terrainArchetypes::detail::evaluateDetachedClastProfile(
                        screeContext, screeWeights, bedrockVolume, anchor.unitDirection, anchor.unitDirection, drive,
                        terrainArchetypes::detail::mixSplitMix64Bits(anchor.cellSeed ^ 0x434C415354564152ULL));
                std::array<terrainArchetypes::detail::ClastClusterMemberCandidate,
                           terrainArchetypes::detail::maximumClastClusterMembers>
                    members{};
                const std::size_t memberCount = terrainArchetypes::detail::generateDetachedClastPowerLawCluster(
                    anchor, anchor.unitDirection, screeContext.planetRadiusMeters, profile, drive, 1.0, members);
                for (std::size_t index = 0U; index < memberCount; ++index) {
                    double eastMeters = 0.0, southMeters = 0.0;
                    if (!terrainArchetypes::detail::projectUnitDirectionToTileChart(
                            wideTile, members[index].unitDirection, eastMeters, southMeters) ||
                        eastMeters < 0.0 || eastMeters >= 64.0 || southMeters < 0.0 || southMeters >= 64.0) {
                        continue;
                    }
                    const std::size_t cellX = std::min<std::size_t>(7U, static_cast<std::size_t>(eastMeters / 8.0));
                    const std::size_t cellY = std::min<std::size_t>(7U, static_cast<std::size_t>(southMeters / 8.0));
                    ++subcellCounts[cellY * 8U + cellX];
                    ++totalCount;
                    if (members[index].scaleMeters >= 1.20) {
                        ++heroCount;
                        heroScaleSum += members[index].scaleMeters;
                    } else if (members[index].scaleMeters >= 0.45) {
                        ++mediumCount;
                    } else {
                        ++shardCount;
                    }
                }
                return true;
            });
        std::size_t emptyCells = 0U;
        const double meanPerCell = static_cast<double>(totalCount) / 64.0;
        double varianceSum = 0.0;
        for (const std::size_t count : subcellCounts) {
            emptyCells += (count == 0U) ? 1U : 0U;
            const double delta = static_cast<double>(count) - meanPerCell;
            varianceSum += delta * delta;
        }
        const double dispersionIndex = meanPerCell > 1.0e-6 ? ((varianceSum / 64.0) / meanPerCell) : 0.0;
        return std::array<double, 6U>{static_cast<double>(heroCount),
                                      static_cast<double>(mediumCount),
                                      static_cast<double>(shardCount),
                                      static_cast<double>(emptyCells) / 64.0,
                                      dispersionIndex,
                                      heroCount > 0U ? heroScaleSum / static_cast<double>(heroCount) : 0.0};
    };

    const auto highFracture = evaluateClastField(0.92);
    const auto lowFracture = evaluateClastField(0.05);
    const bool clastPowerLawValid = highFracture[0U] >= 6.0 && highFracture[1U] > highFracture[0U] &&
                                    highFracture[2U] > highFracture[0U] && highFracture[3U] > 0.15 &&
                                    highFracture[4U] > 1.30 && highFracture[5U] > lowFracture[5U];

    // Confirm sheltered grass relies on Pass 5 soil mantleCoverWeight & stays strictly zero on barren biomes.
    const WorldArchetypeContext forestContext = makeRemainingMigratedContext(ArchetypeIdentifier::HumusCanopyFloor);
    const ArchetypeVolumeSample bareSoilVolume{.linearAlbedoRgb = {0.14f, 0.11f, 0.08f},
                                               .roughness = 0.90f,
                                               .temperatureKelvin = 287.0f,
                                               .primaryMatterClass = volumetricMatterSandstoneSedimentary,
                                               .isFallbackGrey = false};
    const terrainArchetypes::detail::MicroClutterGeologicalDrive soilMantleDrive{
        .mantleCoverWeight = 0.90,
        .soilMantleWeight = 0.90,
        .surficialDepositKind = surficialDepositKindSoilMantle,
        .fromVolumeStack = true,
    };
    const auto habitabilityWithMantle = terrainArchetypes::detail::evaluateGroundVegetationHabitability(
        forestContext, makeSingleArchetypeWeight(ArchetypeIdentifier::HumusCanopyFloor), bareSoilVolume,
        forestContext.unitDirection, forestContext.unitDirection, soilMantleDrive);
    const auto habitabilityWithoutMantle = terrainArchetypes::detail::evaluateGroundVegetationHabitability(
        forestContext, makeSingleArchetypeWeight(ArchetypeIdentifier::HumusCanopyFloor), bareSoilVolume,
        forestContext.unitDirection, forestContext.unitDirection, {});
    const auto glacierTile = evaluateMicroClutterTileInstances(
        makeMicroClutterTestTileBounds(forestContext.unitDirection, 0.0, 0.0, 32.0),
        makeRemainingMigratedContext(ArchetypeIdentifier::GlacialCryosphereTrough), nearLod);
    const auto craterTile = evaluateMicroClutterTileInstances(
        makeMicroClutterTestTileBounds(forestContext.unitDirection, 0.0, 0.0, 32.0), screeContext, nearLod);
    const bool zeroBarrenGrass =
        std::none_of(glacierTile.begin(), glacierTile.end(),
                     [](const auto& record) {
                         return record.categoryCode == microClutterCategoryGroundVegetationTuft;
                     }) &&
        std::none_of(craterTile.begin(), craterTile.end(), [](const auto& record) {
            return record.categoryCode == microClutterCategoryGroundVegetationTuft;
        });
    std::fprintf(stdout,
                 "[INFO] PowerLawClutter (#603): hero=%.0f med=%.0f shard=%.0f openGap=%.2f dispersion=%.2f "
                 "heroScale(hi=%.2fm > lo=%.2fm)\n",
                 highFracture[0U], highFracture[1U], highFracture[2U], highFracture[3U], highFracture[4U],
                 highFracture[5U], lowFracture[5U]);
    return clastPowerLawValid && habitabilityWithMantle.densityWeight > 0.30 &&
           habitabilityWithoutMantle.densityWeight == 0.0 && zeroBarrenGrass;
}

} // namespace derivean::engine::test::detail
