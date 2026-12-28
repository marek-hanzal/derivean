#include "stratified-continuum/StratifiedContinuumTests.hpp"

#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] std::shared_ptr<StratifiedMatterVolumeTile> buildArchNavigationTestTile(const SurfaceExplorer& explorer) {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    constexpr std::uint32_t side = 24U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(side * side);

    // 24x24 m tile centered on explorer.up (local east = explorer.east, local north = -explorer.south):
    // Ground floor [110, 114], open 7 m archway [114, 121] spanning east [6..17] x north [9..14],
    // arch bridge [121, 125] with wetted seepage soffit [121, 123] (S_f = 0.85) under dry cemented cap [123, 125],
    // grounded abutment pillars [110, 125] on east [2..5] and [18..21] across north [9..14].
    const auto makeSpan = [&](double bottom, double top, std::uint32_t materialRow, double porosity, double cement,
                              double saturation) noexcept {
        return makeStratifiedColumnSpan(bottom, top, materialRow, porosity, cement, 0.0, 293.15,
                                        aqueousCarrierFluidRowIndex, saturation, zeroSolutes, catalog);
    };
    for (std::uint32_t northIndex = 0U; northIndex < side; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < side; ++eastIndex) {
            auto& column = columns[northIndex * side + eastIndex];
            const bool insideArchBand = (northIndex >= 9U && northIndex <= 14U);
            const bool isPillar =
                insideArchBand && ((eastIndex >= 2U && eastIndex <= 5U) || (eastIndex >= 18U && eastIndex <= 21U));
            const bool isArchSpan = insideArchBand && (eastIndex >= 6U && eastIndex <= 17U);
            if (isPillar) {
                column.push_back(makeSpan(110.0, 125.0, ferruginousCementedCapSolidRowIndex, 0.12, 0.95, 0.02));
            } else {
                column.push_back(makeSpan(110.0, 114.0, permeableGranularSolidRowIndex, 0.22, 0.70, 0.05));
                if (isArchSpan) {
                    column.push_back(makeSpan(121.0, 123.0, permeableGranularSolidRowIndex, 0.26, 0.65, 0.85));
                    column.push_back(makeSpan(123.0, 125.0, ferruginousCementedCapSolidRowIndex, 0.10, 0.95, 0.02));
                }
            }
        }
    }
    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(side, side, 1.0, -12.0, -12.0, 110.0, std::move(columns), catalog);
    const StratifiedMatterVolumeTileKey explicitKey{
        .cubeFaceIndex = explicitStratifiedTileCubeFaceIndex,
        .tileIndexEast = 77U,
        .tileIndexNorth = 77U,
    };
    return buildExplicitStratifiedMatterVolumeTile(explicitKey, explorer.up, explorer.east, -explorer.south,
                                                   testEarthRadiusMeters, 2.0, catalog, std::move(volume));
}

bool verifyThreeDimensionalArchMeshAndWalkFlyNavigation() {
    SurfaceExplorer baseExplorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(baseExplorer, testEarthRadiusMeters));
    const auto flatPlanetary = buildSyntheticVolumetricPlanet(baseExplorer, SyntheticVolumetricPlanetConfiguration{
                                                                                .baseElevationMeters = 114.0,
                                                                                .eastSlopeGradient = 0.0,
                                                                                .coarseSiliciclasticMeters = 120.0f,
                                                                                .lithificationFraction = 0.85f,
                                                                            });
    auto cache = std::make_shared<StratifiedMatterVolumeTileCache>();
    cache->registerMutableTile(buildArchNavigationTestTile(baseExplorer));
    const SurfaceRelief archRelief{
        .planetaryCells = flatPlanetary,
        .stratifiedContinuumCache = cache,
        .baseRevision = 1U,
        .revision = 1U,
    };

    // 1. Verify Dual Contouring bricks materialize dry floor, Lekner-Dorf wetted soffit, and ferruginous top deck.
    bool foundFloorVertex = false;
    bool foundSoffitVertex = false;
    bool foundDeckVertex = false;
    double dryFloorLumaSum = 0.0;
    double dryFloorCount = 0.0;
    double wetSoffitLumaSum = 0.0;
    double wetSoffitCount = 0.0;
    for (std::int32_t brickElevation = 112; brickElevation <= 124; brickElevation += 4) {
        const VolumetricTerrainBrickKey key{-2, brickElevation, -2, 4U, 0U};
        const VolumetricTerrainBrickMesh brick =
            buildVolumetricTerrainBrickMesh(baseExplorer, *flatPlanetary, testEarthRadiusMeters, key, &archRelief);
        for (const VolumetricTerrainVertex& vertex : brick.vertices) {
            const double luma = 0.2126 * vertex.linearAlbedoRgb.r + 0.7152 * vertex.linearAlbedoRgb.g +
                                0.0722 * vertex.linearAlbedoRgb.b;
            const float elevation = vertex.positionChartMeters.y;
            if (elevation > 113.2f && elevation < 114.8f && vertex.unitNormal.y > 0.75f && vertex.wetness < 0.20f) {
                foundFloorVertex = true;
                dryFloorLumaSum += luma;
                dryFloorCount += 1.0;
            }
            if (elevation > 120.2f && elevation < 121.8f && vertex.unitNormal.y < -0.75f && vertex.wetness > 0.50f) {
                foundSoffitVertex = true;
                wetSoffitLumaSum += luma;
                wetSoffitCount += 1.0;
            }
            if (elevation > 124.2f && elevation < 125.8f && vertex.unitNormal.y > 0.75f && vertex.wetness < 0.20f &&
                vertex.linearAlbedoRgb.r > vertex.linearAlbedoRgb.b * 1.8f) {
                foundDeckVertex = true;
            }
        }
    }
    const double meanDryFloorLuma = dryFloorCount > 0.0 ? (dryFloorLumaSum / dryFloorCount) : 0.0;
    const double meanSoffitLuma = wetSoffitCount > 0.0 ? (wetSoffitLumaSum / wetSoffitCount) : 1.0;
    if (!(foundFloorVertex && foundSoffitVertex && foundDeckVertex && meanSoffitLuma < meanDryFloorLuma * 0.78)) {
        std::printf("stratifiedContinuum FAIL: 3D arch brick mesh (floor=%d soffit=%d deck=%d luma=%.3f/%.3f)\n",
                    static_cast<int>(foundFloorVertex), static_cast<int>(foundSoffitVertex),
                    static_cast<int>(foundDeckVertex), meanSoffitLuma, meanDryFloorLuma);
        return false;
    }

    const auto readFeetElevation = [&](const SurfaceExplorer& explorer) noexcept {
        return hasActiveAbsoluteFlightElevation(explorer)
                   ? explorer.absoluteFlightElevationMeters
                   : (readSurfaceExplorerGroundElevationMeters(explorer, testEarthRadiusMeters, &archRelief) +
                      explorer.altitudeMeters);
    };

    SurfacePlayerCollision collision{};
    constexpr double frameSeconds = 1.0 / 60.0;
    const auto advanceSteps = [&](SurfaceExplorer& explorer, SurfaceMotion motion, int stepCount) {
        for (int frameIndex = 0; frameIndex < stepCount; ++frameIndex) {
            advanceSurfaceExplorer(collision, explorer, motion, testEarthRadiusMeters, 9.81,
                                   maximumSurfaceAltitudeMeters, frameSeconds, &archRelief);
        }
    };

    // 2. WALK straight under the 3D rock arch from south=+6 m (outside) to south=-6 m (past the arch).
    SurfaceExplorer underWalker = baseExplorer;
    underWalker.flying = false;
    underWalker.chartMeters = {0.0, 6.0};
    underWalker.yawRadians = -underWalker.terrainChartYawOffsetRadians.value_or(0.0);
    underWalker.altitudeMeters =
        114.08 - readSurfaceExplorerGroundElevationMeters(underWalker, testEarthRadiusMeters, &archRelief);
    advanceSteps(underWalker, SurfaceMotion{}, 15);
    bool walkedInsideGap = false;
    double maximumWalkFeetMeters = 0.0;
    for (int frameIndex = 0; frameIndex < 145; ++frameIndex) {
        advanceSurfaceExplorer(collision, underWalker, SurfaceMotion{.forward = 1.0}, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, frameSeconds, &archRelief);
        maximumWalkFeetMeters = std::max(maximumWalkFeetMeters, readFeetElevation(underWalker));
        walkedInsideGap = walkedInsideGap || (underWalker.chartMeters.y > -2.0 && underWalker.chartMeters.y < 2.0 &&
                                              underWalker.insideSurfaceGap);
    }
    if (!(collision.hasActiveVolumetricTerrainCollision() && underWalker.grounded && walkedInsideGap &&
          underWalker.chartMeters.y < -3.0 && maximumWalkFeetMeters < 115.0)) {
        std::printf("stratifiedContinuum FAIL: WALK under arch (grounded=%d gap=%d south=%.2f maxFeet=%.3f)\n",
                    static_cast<int>(underWalker.grounded), static_cast<int>(walkedInsideGap),
                    underWalker.chartMeters.y, maximumWalkFeetMeters);
        return false;
    }

    // 3. WALK across the top bridge deck at 125 m.
    SurfaceExplorer deckWalker = baseExplorer;
    deckWalker.flying = false;
    deckWalker.chartMeters = {0.0, 0.0};
    deckWalker.yawRadians = 0.5 * std::numbers::pi - deckWalker.terrainChartYawOffsetRadians.value_or(0.0);
    const double deckGround = readSurfaceExplorerGroundElevationMeters(deckWalker, testEarthRadiusMeters, &archRelief);
    deckWalker.altitudeMeters = 125.10 - deckGround;
    advanceSteps(deckWalker, SurfaceMotion{}, 15);
    advanceSteps(deckWalker, SurfaceMotion{.forward = 1.0}, 35);
    const double deckFeetMeters = readFeetElevation(deckWalker);
    if (!(deckWalker.grounded && std::abs(deckFeetMeters - 125.0) < 0.35 && deckWalker.chartMeters.x > 0.8)) {
        std::printf("stratifiedContinuum FAIL: WALK on top deck (grounded=%d feet=%.3f east=%.2f)\n",
                    static_cast<int>(deckWalker.grounded), deckFeetMeters, deckWalker.chartMeters.x);
        return false;
    }

    // 4. FLY straight through the archway at feet = 116.5 m without snapping to the 125 m bridge roof.
    SurfaceExplorer archFlyer = baseExplorer;
    archFlyer.flying = true;
    archFlyer.chartMeters = {0.0, 7.0};
    archFlyer.yawRadians = -archFlyer.terrainChartYawOffsetRadians.value_or(0.0);
    archFlyer.pitchRadians = 0.0;
    archFlyer.altitudeMeters =
        116.5 - readSurfaceExplorerGroundElevationMeters(archFlyer, testEarthRadiusMeters, &archRelief);
    bool flewInsideGap = false;
    double maximumFlyFeetMeters = 0.0;
    double minimumFlyFeetMeters = 1.0e9;
    const SurfaceMotion forwardFlightMotion{.forward = 1.0, .cruiseMetersPerSecond = 12.0};
    for (int frameIndex = 0; frameIndex < 90; ++frameIndex) {
        advanceSurfaceExplorer(collision, archFlyer, forwardFlightMotion, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, frameSeconds, &archRelief);
        const double feetMeters = readFeetElevation(archFlyer);
        maximumFlyFeetMeters = std::max(maximumFlyFeetMeters, feetMeters);
        minimumFlyFeetMeters = std::min(minimumFlyFeetMeters, feetMeters);
        flewInsideGap = flewInsideGap ||
                        (archFlyer.chartMeters.y > -2.0 && archFlyer.chartMeters.y < 2.0 && archFlyer.insideSurfaceGap);
    }
    if (!(flewInsideGap && archFlyer.chartMeters.y < -5.0 && !archFlyer.insideSurfaceGap &&
          minimumFlyFeetMeters > 115.5 && maximumFlyFeetMeters < 118.0)) {
        std::printf("stratifiedContinuum FAIL: FLY under arch (gap=%d exitGap=%d south=%.2f feet=[%.3f..%.3f])\n",
                    static_cast<int>(flewInsideGap), static_cast<int>(archFlyer.insideSurfaceGap),
                    archFlyer.chartMeters.y, minimumFlyFeetMeters, maximumFlyFeetMeters);
        return false;
    }

    // 5. FLY upward under the arch soffit (121 m) and sideways into abutment pillar -> no roof snap.
    SurfaceExplorer ceilingFlyer = baseExplorer;
    ceilingFlyer.flying = true;
    ceilingFlyer.chartMeters = {0.0, 0.0};
    ceilingFlyer.yawRadians = 0.5 * std::numbers::pi - ceilingFlyer.terrainChartYawOffsetRadians.value_or(0.0);
    ceilingFlyer.pitchRadians = 0.0;
    ceilingFlyer.altitudeMeters = 116.5 - deckGround;
    ceilingFlyer.insideSurfaceGap = true;
    advanceSteps(ceilingFlyer, SurfaceMotion{.vertical = 1.0, .cruiseMetersPerSecond = 12.0}, 30);
    const double soffitClampedFeetMeters = readFeetElevation(ceilingFlyer);
    advanceSteps(ceilingFlyer, forwardFlightMotion, 45);
    const double wallBlockedFeetMeters = readFeetElevation(ceilingFlyer);
    const double expectedMaximumCeilingFeet = 121.0 - static_cast<double>(surfacePlayerHeightMeters) + 0.15;
    if (!(soffitClampedFeetMeters <= expectedMaximumCeilingFeet && wallBlockedFeetMeters < 121.0)) {
        std::printf("stratifiedContinuum FAIL: FLY soffit/wall clamp (soffitFeet=%.3f wallFeet=%.3f east=%.2f)\n",
                    soffitClampedFeetMeters, wallBlockedFeetMeters, ceilingFlyer.chartMeters.x);
        return false;
    }
    return true;
}

} // namespace

bool checkStratifiedContinuumArchNavigation() {
    return verifyThreeDimensionalArchMeshAndWalkFlyNavigation();
}

} // namespace derivean::engine::test
