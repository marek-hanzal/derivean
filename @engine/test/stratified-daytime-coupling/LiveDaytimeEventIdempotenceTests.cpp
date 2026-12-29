#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "seismic-mechanics/schema/LiveSeismicSystem.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/fn/AdvanceLiveStratifiedDaytimeSession.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::stratifiedDaytimeCoupling;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::test::volumetricFixtures;

} // namespace

bool checkLiveDaytimeEventIdempotenceTests() {
    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    SolidMatrixPropertyRow& deckRow = catalog.solidMaterialRows[coarseSiliciclasticEndMemberSolidRowIndex];
    deckRow.uncementedTensileStrengthMegapascals = 0.0;
    deckRow.cementedTensileStrengthMegapascals = 1.70;
    deckRow.shearToTensileStrengthRatio = 4.0;
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};

    constexpr std::uint32_t sideColumns = 48U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(static_cast<std::size_t>(sideColumns) * sideColumns);
    for (std::uint32_t northIndex = 0U; northIndex < sideColumns; ++northIndex) {
        const double localNorth = -24.0 + (static_cast<double>(northIndex) + 0.5);
        for (std::uint32_t eastIndex = 0U; eastIndex < sideColumns; ++eastIndex) {
            const double localEast = -24.0 + (static_cast<double>(eastIndex) + 0.5);
            const std::size_t columnIndex =
                static_cast<std::size_t>(northIndex) * static_cast<std::size_t>(sideColumns) + eastIndex;
            auto& spans = columns[columnIndex];
            if (localEast >= -4.0 && localEast <= 4.0 && localNorth >= -3.0 && localNorth <= 3.0) {
                spans.push_back(makeStratifiedColumnSpan(0.0, 2.0, maficSilicateEndMemberSolidRowIndex, 0.04, 0.90, 0.0,
                                                         293.15, aqueousCarrierFluidRowIndex, 0.0, zeroSolutes,
                                                         catalog));
                spans.push_back(makeStratifiedColumnSpan(10.0, 12.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.22,
                                                         0.50, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.0,
                                                         zeroSolutes, catalog));
            } else if (localEast >= -4.0 && localEast <= 4.0) {
                spans.push_back(makeStratifiedColumnSpan(0.0, 2.0, maficSilicateEndMemberSolidRowIndex, 0.04, 0.90, 0.0,
                                                         293.15, aqueousCarrierFluidRowIndex, 0.0, zeroSolutes,
                                                         catalog));
            } else {
                spans.push_back(makeStratifiedColumnSpan(0.0, 12.0, maficSilicateEndMemberSolidRowIndex, 0.04, 0.92,
                                                         0.0, 293.15, aqueousCarrierFluidRowIndex, 0.0, zeroSolutes,
                                                         catalog));
            }
        }
    }
    StratifiedMatterVolume volume = buildStratifiedVolumeFromColumnSpans(sideColumns, sideColumns, 1.0, -24.0, -24.0,
                                                                         0.0, std::move(columns), catalog);
    auto tileCache = std::make_shared<StratifiedMatterVolumeTileCache>(4U);
    tileCache->registerMutableTile(buildExplicitStratifiedMatterVolumeTile(
        StratifiedMatterVolumeTileKey{explicitStratifiedTileCubeFaceIndex, 300U, 300U}, explorer.up, explorer.east,
        -explorer.south, testEarthRadiusMeters, 0.0, catalog, std::move(volume)));

    surfaceBolides::LiveBolideCraterLedger craterLedger{};
    const glm::dvec3 craterDirection = glm::normalize(explorer.up + (12.0 / testEarthRadiusMeters) * explorer.east);
    surfaceBolides::PersistentBolideCraterEdit craterEdit{};
    craterEdit.eventIdentifier = 7001U;
    craterEdit.crater.centerDirectionX = static_cast<float>(craterDirection.x);
    craterEdit.crater.centerDirectionY = static_cast<float>(craterDirection.y);
    craterEdit.crater.centerDirectionZ = static_cast<float>(craterDirection.z);
    craterEdit.crater.rimRadiusMeters = 5.0F;
    craterEdit.crater.excavationDepthMeters = 3.5F;
    if (!craterLedger.craters.append(craterEdit)) {
        return false;
    }

    seismicMechanics::LiveSeismicSystem seismicSystem{};
    seismicSystem.currentTimestamp =
        liveSurfaceTime::ExactLiveSurfaceTimestamp{.wholeSeconds = 10, .fractionalSeconds = 0.35};
    seismicMechanics::SeismicWaveEvent wave{};
    wave.eventIdentifier = 8002U;
    wave.originTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp{.wholeSeconds = 10, .fractionalSeconds = 0.0};
    wave.epicenterDirectionUnit = glm::normalize(explorer.up + (200.0 / testEarthRadiusMeters) * explorer.east);
    wave.planetRadiusMeters = testEarthRadiusMeters;
    wave.hypocenterDepthMeters = 200.0;
    wave.seismicMomentNewtonMeters = 2.0e18;
    wave.momentMagnitude = 6.2;
    seismicSystem.activeWaves.push_back(wave);

    const SurfaceRelief relief{
        .stratifiedContinuumCache = tileCache,
        .sourceRunIdentity = 88U,
        .sourceMatterRevision = 1U,
    };
    StratifiedDaytimeSessionState sessionState{};
    const LiveStratifiedDaytimeStepInputs inputs{
        .relief = &relief,
        .observerDirectionUnit = explorer.up,
        .planetRadiusMeters = testEarthRadiusMeters,
        .surfaceGravityMetersPerSecondSquared = 9.80665,
        .stepDeltaSeconds = 0.5,
        .liveBolideCraterLedger = &craterLedger,
        .liveSeismicSystem = &seismicSystem,
        .ensureNearFieldTiles = false,
    };

    const LiveStratifiedDaytimeStepOutcome firstOutcome = advanceLiveStratifiedDaytimeSession(sessionState, inputs);
    const auto tileAfterFirst = tileCache->findResidentTileCoveringDirection(explorer.up);
    const double craterCenterTopAfterFirst =
        tileAfterFirst ? getColumnSpans(tileAfterFirst->volume, 36U, 24U).back().topElevationMeters : 0.0;
    const LiveStratifiedDaytimeStepOutcome secondOutcome = advanceLiveStratifiedDaytimeSession(sessionState, inputs);
    const auto tileAfterSecond = tileCache->findResidentTileCoveringDirection(explorer.up);
    const double craterCenterTopAfterSecond =
        tileAfterSecond ? getColumnSpans(tileAfterSecond->volume, 36U, 24U).back().topElevationMeters : 0.0;

    std::vector<std::vector<StratifiedColumnSpan>> flatColumns(16U * 16U);
    for (auto& column : flatColumns) {
        column.push_back(makeStratifiedColumnSpan(0.0, 4.0, maficSilicateEndMemberSolidRowIndex, 0.04, 0.95, 0.0,
                                                  293.15, aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog));
    }
    auto idleCache = std::make_shared<StratifiedMatterVolumeTileCache>(4U);
    idleCache->registerMutableTile(buildExplicitStratifiedMatterVolumeTile(
        StratifiedMatterVolumeTileKey{explicitStratifiedTileCubeFaceIndex, 301U, 301U}, explorer.up, explorer.east,
        -explorer.south, testEarthRadiusMeters, 0.0, catalog,
        buildStratifiedVolumeFromColumnSpans(16U, 16U, 1.0, -8.0, -8.0, 0.0, std::move(flatColumns), catalog)));
    const SurfaceRelief idleRelief{
        .stratifiedContinuumCache = idleCache,
        .sourceRunIdentity = 89U,
        .sourceMatterRevision = 1U,
    };
    const std::uint64_t idleRevisionBefore = idleCache->mutationRevision();
    StratifiedDaytimeSessionState idleSession{};
    const LiveStratifiedDaytimeStepOutcome idleOutcome =
        advanceLiveStratifiedDaytimeSession(idleSession, LiveStratifiedDaytimeStepInputs{
                                                             .relief = &idleRelief,
                                                             .observerDirectionUnit = explorer.up,
                                                             .planetRadiusMeters = testEarthRadiusMeters,
                                                             .stepDeltaSeconds = 0.5,
                                                             .ensureNearFieldTiles = false,
                                                         });
    const std::uint64_t idleRevisionAfter = idleCache->mutationRevision();

    if (!firstOutcome.allTileStepsAccepted || firstOutcome.newlyAppliedBolideCraterCount != 1U ||
        firstOutcome.newlyAppliedSeismicWaveCount != 1U ||
        !(firstOutcome.totalImpactorExcavatedSolidMassKilograms > 1000.0) ||
        firstOutcome.totalCoseismicCollapsedSpanCount == 0U || secondOutcome.newlyAppliedBolideCraterCount != 0U ||
        secondOutcome.newlyAppliedSeismicWaveCount != 0U ||
        secondOutcome.totalImpactorExcavatedSolidMassKilograms != 0.0 ||
        secondOutcome.totalCoseismicCollapsedSpanCount != 0U || !(craterCenterTopAfterFirst < 10.0) ||
        craterCenterTopAfterSecond < craterCenterTopAfterFirst - 1.0e-3 || idleOutcome.anyTileMutated ||
        idleRevisionAfter != idleRevisionBefore) {
        std::printf("stratifiedDaytimeCoupling FAIL: event idempotence (bolide=%zu/%zu seismic=%zu/%zu excav=%.1f/%.1f "
                    "collapse=%llu/%llu craterTop=%.3f/%.3f idleRev=%llu/%llu)\n",
                    firstOutcome.newlyAppliedBolideCraterCount, secondOutcome.newlyAppliedBolideCraterCount,
                    firstOutcome.newlyAppliedSeismicWaveCount, secondOutcome.newlyAppliedSeismicWaveCount,
                    firstOutcome.totalImpactorExcavatedSolidMassKilograms,
                    secondOutcome.totalImpactorExcavatedSolidMassKilograms,
                    static_cast<unsigned long long>(firstOutcome.totalCoseismicCollapsedSpanCount),
                    static_cast<unsigned long long>(secondOutcome.totalCoseismicCollapsedSpanCount),
                    craterCenterTopAfterFirst, craterCenterTopAfterSecond,
                    static_cast<unsigned long long>(idleRevisionBefore),
                    static_cast<unsigned long long>(idleRevisionAfter));
        return false;
    }
    return true;
}

bool checkLiveDaytimeOverlapAndIdempotenceTests() {
    return checkLiveDaytimeOverlapConservationTests() && checkLiveDaytimeEventIdempotenceTests() &&
           checkLiveDaytimeReviewRegressionTests() && checkLiveDaytimeConcurrentCommitRollbackTests();
}

} // namespace derivean::engine::test
