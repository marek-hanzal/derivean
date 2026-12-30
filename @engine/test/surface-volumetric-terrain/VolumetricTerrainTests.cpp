#include "surface-volumetric-terrain/VolumetricTerrainTests.hpp"

#include "surface-volumetric-terrain/DayTimeCacheContinuityTests.hpp"
#include "surface-volumetric-terrain/SubmergedLiveOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricCoastalFlowOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricGeologicalStackBrickTests.hpp"
#include "surface-volumetric-terrain/VolumetricLiveOverlayAndParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricRendererPhaseOneChecks.hpp"
#include "surface-volumetric-terrain/VolumetricSeaIceLiveOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainBenchmarkTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainCollisionTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainCoreChecks.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainFootprintTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainInvarianceTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainSeamTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;
using volumetricCoreChecks::buildOverhangTestStratifiedTile;

[[nodiscard]] bool checkTrueThreeDimensionalOverhangs() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto basePlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                         .baseElevationMeters = 118.0,
                                                                         .eastSlopeGradient = 0.0,
                                                                         .coarseSiliciclasticMeters = 240.0f,
                                                                         .fineSiliciclasticMeters = 160.0f,
                                                                         .lithificationFraction = 0.90f,
                                                                     });
    auto stratifiedCache = std::make_shared<stratifiedContinuum::StratifiedMatterVolumeTileCache>();
    stratifiedCache->registerMutableTile(buildOverhangTestStratifiedTile(explorer, 118.0, 120.2, 123.0));
    const surfaceExplorer::SurfaceRelief overhangRelief{
        .planetaryCells = basePlanet,
        .stratifiedContinuumCache = stratifiedCache,
        .baseRevision = 1U,
        .revision = 1U,
    };

    const VolumetricTerrainColumnGrid columnGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *basePlanet, testEarthRadiusMeters, -4, -4, 4U, &overhangRelief);
    std::uint32_t maximumVerticalCrossings = 0U;
    for (std::uint32_t cornerZ = 1U; cornerZ <= 17U; ++cornerZ) {
        for (std::uint32_t cornerX = 1U; cornerX <= 17U; ++cornerX) {
            const VolumetricTerrainColumnContext& column =
                columnGrid.cornerColumns[static_cast<std::size_t>(cornerZ) * columnGrid.cornerCountPerSide + cornerX];
            const double startY = 115.0;
            constexpr int verticalProbeSteps = 120;
            constexpr double verticalProbeStepMeters = 12.0 / static_cast<double>(verticalProbeSteps);
            bool previousSolid =
                evaluateVolumetricTerrainSignedDistanceMeters(
                    column, {column.chartPositionMeters.x, startY, column.chartPositionMeters.y}) < 0.0;
            std::uint32_t crossingCount = 0U;
            for (int probeIndex = 1; probeIndex <= verticalProbeSteps; ++probeIndex) {
                const double elevationY = startY + static_cast<double>(probeIndex) * verticalProbeStepMeters;
                const bool currentSolid =
                    evaluateVolumetricTerrainSignedDistanceMeters(
                        column, {column.chartPositionMeters.x, elevationY, column.chartPositionMeters.y}) < 0.0;
                if (currentSolid != previousSolid) {
                    ++crossingCount;
                    previousSolid = currentSolid;
                }
            }
            maximumVerticalCrossings = std::max(maximumVerticalCrossings, crossingCount);
        }
    }

    const std::vector<VolumetricTerrainBrickKey> activeKeys = planVolumetricTerrainBricksFromColumnGrid(columnGrid);
    std::uint32_t overhangTriangleCount = 0U;
    float minimumOverhangNormalY = 1.0f;
    for (const VolumetricTerrainBrickKey& key : activeKeys) {
        const VolumetricTerrainBrickMesh mesh = buildVolumetricTerrainBrickMesh(columnGrid, key);
        for (std::size_t offset = 0U; offset + 2U < mesh.triangleIndices.size(); offset += 3U) {
            const float averageNormalY = (mesh.vertices[mesh.triangleIndices[offset]].unitNormal.y +
                                          mesh.vertices[mesh.triangleIndices[offset + 1U]].unitNormal.y +
                                          mesh.vertices[mesh.triangleIndices[offset + 2U]].unitNormal.y) /
                                         3.0f;
            minimumOverhangNormalY = std::min(minimumOverhangNormalY, averageNormalY);
            if (averageNormalY < -0.90f) {
                ++overhangTriangleCount;
            }
        }
    }

    // Confirm a bare smooth synthetic hillside without a StratifiedMatterVolumeTile produces zero synthetic 1D
    // terraces.
    const auto bareHillPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                             .baseElevationMeters = 120.0,
                                                                             .eastSlopeGradient = 0.65,
                                                                             .coarseSiliciclasticMeters = 240.0f,
                                                                             .fineSiliciclasticMeters = 160.0f,
                                                                             .lithificationFraction = 0.90f,
                                                                             .brittleDamage = 0.0f,
                                                                         });
    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext bareColumn =
        sampleVolumetricTerrainColumn(explorer, *bareHillPlanet, testEarthRadiusMeters, {6.0, 2.0}, hint, 0.25, 1.0);
    const double bareBedResidualMeters = std::abs(
        evaluateVolumetricTerrainSignedDistanceMeters(bareColumn, {6.0, bareColumn.solidBedElevationMeters, 2.0}));

    const bool passed = maximumVerticalCrossings >= 3U && overhangTriangleCount >= 8U &&
                        minimumOverhangNormalY < -0.90f && bareBedResidualMeters < 1.0e-6;
    std::printf("[volumetric-terrain] overhangs maxVerticalCrossings=%u overhangTris=%u minNormalY=%.3f "
                "bareHillResidual=%.2e m\n",
                maximumVerticalCrossings, overhangTriangleCount, minimumOverhangNormalY, bareBedResidualMeters);
    return passed;
}

[[nodiscard]] bool checkRegionalFractureAndAlluvialCoupling() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto steepPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                          .baseElevationMeters = 120.0,
                                                                          .eastSlopeGradient = 1.15,
                                                                          .coarseSiliciclasticMeters = 240.0f,
                                                                          .fineSiliciclasticMeters = 160.0f,
                                                                          .lithificationFraction = 0.90f,
                                                                          .brittleDamage = 0.15f,
                                                                      });
    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    VolumetricTerrainColumnContext baseColumn =
        sampleVolumetricTerrainColumn(explorer, *steepPlanet, testEarthRadiusMeters, {6.0, 2.0}, hint, 0.25, 1.0);
    baseColumn.macroGradientEast = 1.15;
    baseColumn.macroGradientSouth = 0.0;
    baseColumn.hasGeologicalStackRecipe = false;
    baseColumn.geologicalStackRecipeWeight = 0.0f;

    baseColumn.primaryArchetype = terrainArchetypes::ArchetypeIdentifier::Fallback;
    baseColumn.isArchetypeFallbackGrey = true;
    const detail::PreparedVolumetricColumn fallbackPrepared = detail::prepareVolumetricColumn(baseColumn);

    baseColumn.brittleDamage = 0.05;
    baseColumn.layerStack.talusScreeCoverFraction = 0.0f;
    VolumetricTerrainColumnContext fracturedColumn = baseColumn;
    fracturedColumn.brittleDamage = 0.95;
    fracturedColumn.layerStack.talusScreeCoverFraction = 0.85f;
    const detail::VolumetricBedrockSculptingDrives baseDrives =
        detail::computeVolumetricBedrockSculptingDrives(baseColumn, 1.15, 1.0);
    const detail::VolumetricBedrockSculptingDrives fracturedDrives =
        detail::computeVolumetricBedrockSculptingDrives(fracturedColumn, 1.15, 1.0);

    // Verify P0.1 arch undercut extent and P0.8 mixPreparedVolumetricColumns non-null stack invariant.
    terrainArchetypes::GeologicalStackRecipe archRecipe = terrainArchetypes::jointedBlockyBedrockRecipe;
    archRecipe.basalArchApertureHeightMeters = 24.0;
    archRecipe.basalArchFloorClearanceMeters = 12.0;
    const detail::GeologicalStackVerticalExtent archExtent =
        detail::computeGeologicalVolumeStackVerticalExtentMeters(archRecipe, 0.5, 0.7, 175.0, 120.0);

    VolumetricTerrainColumnContext activeStackColumn = baseColumn;
    activeStackColumn.isArchetypeFallbackGrey = false;
    activeStackColumn.primaryArchetype = terrainArchetypes::ArchetypeIdentifier::JointedArenitePillarField;
    activeStackColumn.hasGeologicalStackRecipe = true;
    activeStackColumn.geologicalStackRecipeWeight = 1.0f;
    activeStackColumn.geologicalStackRecipe = archRecipe;
    activeStackColumn.overriddenByLiveSurfaceEdit = false;
    const terrainArchetypes::OwnedGeologicalColumnStack ownedStack =
        prepareVolumetricGeologicalColumnStack(activeStackColumn, nullptr);
    const detail::PreparedVolumetricColumn activePrepared =
        detail::prepareVolumetricColumn(activeStackColumn, &ownedStack.columnStack);
    VolumetricTerrainColumnContext liveEditedColumn = activeStackColumn;
    liveEditedColumn.overriddenByLiveSurfaceEdit = true;
    const detail::PreparedVolumetricColumn livePrepared =
        detail::prepareVolumetricColumn(liveEditedColumn, &ownedStack.columnStack);
    const detail::PreparedVolumetricColumn mixedLeft =
        detail::mixPreparedVolumetricColumns(livePrepared, activePrepared, 0.25);
    const detail::PreparedVolumetricColumn mixedRight =
        detail::mixPreparedVolumetricColumns(activePrepared, livePrepared, 0.75);
    const bool mixedNullSafe =
        (mixedLeft.geologicalStackWeight <= 1.0e-5 ||
         (mixedLeft.geologicalColumnStack != nullptr && mixedLeft.geologicalStackRecipe != nullptr)) &&
        (mixedRight.geologicalStackWeight <= 1.0e-5 ||
         (mixedRight.geologicalColumnStack != nullptr && mixedRight.geologicalStackRecipe != nullptr));

    const bool passed = fallbackPrepared.sculptingWeight == 0.0 && fallbackPrepared.fractureActivity == 0.0 &&
                        fracturedDrives.fractureActivity > baseDrives.fractureActivity + 0.15 &&
                        fracturedDrives.talusWeight > baseDrives.talusWeight + 0.25 &&
                        archExtent.undercutMeters > 40.0 && mixedNullSafe;
    std::printf("[volumetric-terrain] bedrock-coupling fracture=(%.2f->%.2f) talus=(%.2f->%.2f) archUndercut=%.1f m "
                "mixedNullSafe=%d\n",
                baseDrives.fractureActivity, fracturedDrives.fractureActivity, baseDrives.talusWeight,
                fracturedDrives.talusWeight, archExtent.undercutMeters, mixedNullSafe ? 1 : 0);
    return passed;
}

} // namespace

bool checkSurfaceVolumetricTerrain() {
    bool allPassed = checkTrueThreeDimensionalOverhangs();
    allPassed = volumetricCoreChecks::checkSmoothClayHillAndLocalCracks() && allPassed;
    allPassed = volumetricCoreChecks::checkSnowSheddingAndGlacierContinuity() && allPassed;
    allPassed = checkRegionalFractureAndAlluvialCoupling() && allPassed;
    allPassed = volumetricFootprintChecks::checkSteepFootprintAndSubmergedSeabed() && allPassed;
    allPassed = volumetricInvariance::checkObserverInvarianceAndCoarseLevelOfDetailHandoff() && allPassed;
    allPassed = volumetricInvariance::checkThreeDimensionalMeshNyquistAttenuation() && allPassed;
    allPassed = volumetricInvariance::checkChartRebaseInvariance() && allPassed;
    allPassed = volumetricSeams::checkWatertightHorizontalAndVerticalBrickSeams() && allPassed;
    allPassed = volumetricBenchmarks::checkHorizonTaperAndMagmaOceanIsolation() && allPassed;
    allPassed = volumetricBenchmarks::checkPerformancePlanningAndCache() && allPassed;
    allPassed = volumetricCollision::checkVolumetricTerrainCollisionAndFlight() && allPassed;
    allPassed = volumetricParity::checkVolumetricLiveOverlayAndParityContracts() && allPassed;
    allPassed = submergedOverlayParity::checkSubmergedLiveOverlayAndSeaIceCollisionParity() && allPassed;
    allPassed = volumetricSeaIceParity::checkVolumetricSeaIceLiveOverlayAndWaterCollisionParity() && allPassed;
    allPassed = volumetricCoastalFlowParity::checkCoastalFlowOverlayAndDrawdownParity() && allPassed;
    allPassed = dayTimeContinuity::checkDayTimeCacheContinuityAndLocalizedInvalidation() && allPassed;
    allPassed = volumetricRendererPhaseOne::checkRendererPhaseOneVolumetricContracts() && allPassed;
    allPassed = volumetricGeologicalStackTests::checkVolumeStackBandADualContouringAndJolt() && allPassed;
    return allPassed;
}

} // namespace derivean::engine::test
