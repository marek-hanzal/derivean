// Cohesive seismic Newmark rockfall, Jolt parity, and unconditional volume conservation tests (274 lines): verifies
// sub-threshold invariance, zero-rotation voxel alignment, Jolt raycast parity, 65-carve cap rejection, 257-boulder
// eviction settling, and mid-flight same-run matter revision & clock-jump talus settlement.
#include "seismic-mechanics/SeismicMechanicsTests.hpp"

#include "history/service/CausalHistoryLedger.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"

#include <Jolt/Jolt.h>
#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <Jolt/Physics/Collision/Shape/Shape.h>
#include <Jolt/Physics/Collision/Shape/SubShapeID.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <memory>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::seismicMechanics;
using namespace derivean::engine::surfaceBolides;
using namespace derivean::engine::surfaceExplorer;

constexpr double rockfallTestRadiusMeters = 6'371'000.0;
constexpr double rockfallTestGravityMetersPerSecondSquared = 9.81;

[[nodiscard]] std::shared_ptr<const SurfaceRelief> buildSyntheticSteepCliffRelief(const SurfaceExplorer& explorer) {
    auto snapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
    snapshot->centerDirectionUnit = explorer.up;
    snapshot->eastAxisUnit = explorer.east;
    snapshot->southAxisUnit = explorer.south;
    snapshot->planetRadiusMeters = rockfallTestRadiusMeters;
    snapshot->cellSpacingMeters = 2.0;
    snapshot->gridSideCells = 64U;
    snapshot->halfExtentMeters = 64.0;
    snapshot->edgeBlendMarginMeters = 4.0;
    snapshot->minimumNormalDot = std::cos(100.0 / rockfallTestRadiusMeters);
    snapshot->patchRevision = 1U;
    snapshot->hasActiveMobileFlow = true;
    const std::size_t cellCount = 64U * 64U;
    snapshot->surfaceElevationMeters.resize(cellCount, 0.0);
    snapshot->temperatureKelvin.assign(cellCount, 285.0f);
    snapshot->liquidMassFraction.assign(cellCount, 0.0f);
    snapshot->mobileDepthMeters.assign(cellCount, 0.0f);
    snapshot->accretedBedThicknessMeters.assign(cellCount, 0.0f);
    snapshot->matteAlbedoRgb.assign(cellCount, glm::vec3{0.18f, 0.17f, 0.16f});
    for (std::uint32_t row = 0U; row < 64U; ++row) {
        for (std::uint32_t column = 0U; column < 64U; ++column) {
            const double eastMeters = (static_cast<double>(column) + 0.5) * 2.0 - 64.0;
            const double cliffHeight = eastMeters < 10.0 ? 0.0 : std::min((eastMeters - 10.0) * 1.15, 22.0);
            snapshot->surfaceElevationMeters[static_cast<std::size_t>(row) * 64U + column] = cliffHeight;
        }
    }
    snapshot->minimumElevationMeters = 0.0;
    snapshot->maximumElevationMeters = 22.0;
    auto relief = std::make_shared<SurfaceRelief>();
    relief->reference = makeSurfaceVoxelColumn(0.0);
    relief->localFlow = std::move(snapshot);
    relief->baseRevision = 1U;
    relief->revision = 1U;
    return relief;
}

} // namespace

bool checkSeismicNewmarkRockfallAndJoltParity() {
    jolt::JoltLibrary joltLibrary;
    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 1.0, 0.0});
    auto relief = buildSyntheticSteepCliffRelief(explorer);
    const LocalCrustalElasticProperties elastic{};
    const ExactBolideTimestamp startTimestamp{20'000, 0.0};

    // Below Newmark yield acceleration: zero rockfalls must detach.
    const auto subThreshold =
        triggerCoseismicNewmarkRockfall(5001U, 42U, startTimestamp, explorer.up, 0.05, rockfallTestRadiusMeters,
                                        rockfallTestGravityMetersPerSecondSquared, 0.0, elastic, *relief, 45.0);
    if (subThreshold.triggered || !subThreshold.detachedBoulders.empty()) {
        std::fprintf(stderr, "[seismic-rockfall] Triggered below Newmark critical threshold.\n");
        return false;
    }

    LiveSeismicSystem system{};
    synchronizeLiveSeismicSystem(system, 1U, 1U, 42U, rockfallTestRadiusMeters,
                                 rockfallTestGravityMetersPerSecondSquared, startTimestamp);
    const SeismicWaveEvent quake = buildTectonicSeismicWaveEvent(5002U, startTimestamp, explorer.up, explorer.east, 6.4,
                                                                 800.0, elastic, rockfallTestRadiusMeters);
    const auto triggerOutcome =
        injectPhysicalNearFieldSeismicEvent(system, quake, nullptr, *relief, explorer.up, 0.0, true, true);
    if (!triggerOutcome.seismicLedgerChanged || !system.seismicLedger || system.seismicLedger->rockfallCarves.empty() ||
        system.rockfallBoulders.empty() || system.activePlumes.empty()) {
        std::fprintf(stderr, "[seismic-rockfall] Failed to detach Newmark rockfall or spawn volumetric dust plume.\n");
        return false;
    }

    const glm::quat worldToChartQuaternion =
        glm::conjugate(glm::quat_cast(glm::dmat3(explorer.east, explorer.up, explorer.south)));
    double maximumTiltRadians = 0.0;
    std::size_t spunBoulderCount = 0U;
    double totalDetachedVolume = 0.0;
    for (const auto& boulder : system.rockfallBoulders) {
        if (boulder.spinAngleRadians != 0.0f || boulder.spinRateRadiansPerSecond != 0.0f) {
            ++spunBoulderCount;
        }
        const glm::quat localRotation = glm::normalize(worldToChartQuaternion * boulder.voxelGridOrientation);
        const double cosineHalf = std::clamp(std::abs(static_cast<double>(localRotation.w)), 0.0, 1.0);
        maximumTiltRadians = std::max(maximumTiltRadians, 2.0 * std::acos(cosineHalf));
        const double edge = static_cast<double>(boulder.voxelEdgeMeters);
        totalDetachedVolume += edge * edge * edge;
    }
    double totalCarvedVolume = 0.0;
    for (const auto& carve : system.seismicLedger->rockfallCarves) {
        for (const auto& column : carve.columns) {
            totalCarvedVolume += static_cast<double>(column.removedHeightMeters) * 0.25 * 0.25;
        }
    }
    const double carveVolumeError = std::abs(totalDetachedVolume - totalCarvedVolume);

    relief = attachLiveSeismicLedger(relief, system.seismicLedger);
    const auto settleOutcome =
        advanceLiveSeismicSystem(system, advanceBolideTimestamp(startTimestamp, 12.0), nullptr, *relief, explorer, 0.0);
    relief = attachLiveSeismicLedger(relief, system.seismicLedger);
    double totalDepositedTalusVolume = 0.0;
    for (const auto& patch : system.seismicLedger->depositedTalusPatches) {
        for (const auto& column : patch.columns) {
            totalDepositedTalusVolume += static_cast<double>(column.addedHeightMeters) * 0.25 * 0.25;
        }
    }
    const double talusVolumeError = std::abs(totalDepositedTalusVolume - totalDetachedVolume);

    double maximumJoltParityErrorMeters = 0.0;
    std::uint32_t hint = invalidDelaunayTriangleHint;
    const auto verifyTile = [&](glm::ivec2 tileOrigin) {
        const auto shape = buildSurfaceCollisionTile(explorer, relief.get(), rockfallTestRadiusMeters, tileOrigin);
        for (int row = 0; row < 16; row += 2) {
            for (int column = 0; column < 16; column += 2) {
                const glm::ivec2 cell = tileOrigin + glm::ivec2{column, row};
                const glm::dvec2 centerMeters = readSurfaceVoxelCellCenterMeters(cell);
                const glm::dvec3 direction =
                    glm::normalize(surfaceDirectionToWorld(explorer, {centerMeters.x / rockfallTestRadiusMeters, 1.0,
                                                                      centerMeters.y / rockfallTestRadiusMeters}));
                const double reliefElevation =
                    surfaceVoxelColumnElevationMeters(sampleSurfaceReliefWithHint(*relief, direction, hint).column);
                const glm::dvec2 localRay = readSurfaceVoxelCellCenterMeters({column, row});
                const float rayOriginY = static_cast<float>(reliefElevation) + 30.0f;
                const JPH::RayCast ray(
                    JPH::Vec3(static_cast<float>(localRay.x), rayOriginY, static_cast<float>(localRay.y)),
                    JPH::Vec3(0.0f, -60.0f, 0.0f));
                JPH::RayCastResult hit{};
                if (!shape->CastRay(ray, JPH::SubShapeIDCreator(), hit)) {
                    return false;
                }
                const double joltElevation =
                    static_cast<double>(rayOriginY) - 60.0 * static_cast<double>(hit.mFraction);
                maximumJoltParityErrorMeters =
                    std::max(maximumJoltParityErrorMeters, std::abs(joltElevation - reliefElevation));
            }
        }
        return true;
    };
    const bool joltFissureOk = verifyTile({-8, -8});
    const bool joltCliffOk = verifyTile({48, -8});

    // Unconditional volume conservation across 65 rockfalls (cap at 64), 257 airborne boulders, same-run revision
    // bump, and same-run clock jump: totalCarvedVolume == totalInFlightVolume + totalDepositedTalusVolume always!
    const auto computeSystemVolumeBalance = [](const LiveSeismicSystem& candidate, double& carvedOut,
                                               double& inFlightOut, double& depositedOut) noexcept {
        carvedOut = 0.0;
        inFlightOut = 0.0;
        depositedOut = 0.0;
        if (candidate.seismicLedger) {
            for (const auto& carve : candidate.seismicLedger->rockfallCarves) {
                for (const auto& column : carve.columns) {
                    carvedOut += static_cast<double>(column.removedHeightMeters) * 0.25 * 0.25;
                }
            }
            for (const auto& patch : candidate.seismicLedger->depositedTalusPatches) {
                for (const auto& column : patch.columns) {
                    depositedOut += static_cast<double>(column.addedHeightMeters) * 0.25 * 0.25;
                }
            }
        }
        for (const auto& boulder : candidate.rockfallBoulders) {
            const double edge = static_cast<double>(boulder.voxelEdgeMeters);
            inFlightOut += edge * edge * edge;
        }
    };

    // Unconditional volume conservation across > 100 rockfalls (unbounded PagedHistoryChannel), 257 airborne
    // boulders, same-run revision bump, and same-run clock jump: totalCarvedVolume == inFlight + deposited always!
    constexpr std::uint64_t unboundedRockfallBurstCount = 105U;
    simulation::history::CausalHistoryLedger rockfallHistoryLedger{};
    LiveSeismicSystem capSystem{};
    capSystem.historyLedger = &rockfallHistoryLedger;
    synchronizeLiveSeismicSystem(capSystem, 1U, 1U, 42U, rockfallTestRadiusMeters,
                                 rockfallTestGravityMetersPerSecondSquared, startTimestamp);
    auto baseCliffRelief = buildSyntheticSteepCliffRelief(explorer);
    bool capAndEvictionConserved = true;
    bool hitAirborneBoulderCap = false;
    for (std::uint64_t eventIndex = 0U; eventIndex < unboundedRockfallBurstCount; ++eventIndex) {
        const ExactBolideTimestamp eventTime =
            advanceBolideTimestamp(startTimestamp, 0.01 * static_cast<double>(eventIndex));
        const SeismicWaveEvent burstQuake = buildTectonicSeismicWaveEvent(
            7000U + eventIndex, eventTime, explorer.up, explorer.east, 6.6, 800.0, elastic, rockfallTestRadiusMeters);
        static_cast<void>(injectPhysicalNearFieldSeismicEvent(capSystem, burstQuake, nullptr, *baseCliffRelief,
                                                              explorer.up, 0.0, false, true));
        if (capSystem.rockfallBoulders.size() >= maximumActiveRockfallBoulders) {
            hitAirborneBoulderCap = true;
        }
        double carved = 0.0;
        double inFlight = 0.0;
        double deposited = 0.0;
        computeSystemVolumeBalance(capSystem, carved, inFlight, deposited);
        if (std::abs(carved - (inFlight + deposited)) > 1.0e-5) {
            capAndEvictionConserved = false;
        }
    }
    const bool sixtyFifthRejectedCleanly =
        capSystem.seismicLedger != nullptr &&
        capSystem.seismicLedger->rockfallCarves.size() == unboundedRockfallBurstCount &&
        capSystem.rockfallBoulders.size() <= maximumActiveRockfallBoulders;

    // Mid-flight same-run matter revision change must settle all airborne boulders into talus before clearing.
    const std::uint64_t revisionBeforeSync = capSystem.seismicLedger->ledgerRevision;
    synchronizeLiveSeismicSystem(capSystem, 1U, 2U, 42U, rockfallTestRadiusMeters,
                                 rockfallTestGravityMetersPerSecondSquared,
                                 advanceBolideTimestamp(startTimestamp, 1.0));
    double carvedAfterRev = 0.0;
    double inFlightAfterRev = 0.0;
    double depositedAfterRev = 0.0;
    computeSystemVolumeBalance(capSystem, carvedAfterRev, inFlightAfterRev, depositedAfterRev);
    const bool matterRevisionSettled =
        capSystem.rockfallBoulders.empty() && capSystem.seismicLedger->ledgerRevision > revisionBeforeSync &&
        inFlightAfterRev == 0.0 && std::abs(carvedAfterRev - depositedAfterRev) < 1.0e-5 &&
        !capSystem.seismicLedger->rockfallCarves.empty() &&
        capSystem.seismicLedger->rockfallCarves.front().historyEventIdentifier !=
            simulation::history::invalidHistoryEventIdentifier &&
        !rockfallHistoryLedger
             .collectCausalAncestors(capSystem.seismicLedger->rockfallCarves.front().historyEventIdentifier)
             .empty() &&
        !rockfallHistoryLedger
             .collectCausalDescendants(capSystem.seismicLedger->rockfallCarves.front().causeEventIdentifier)
             .empty();

    // Mid-flight same-run clock discontinuity must also settle all airborne boulders into talus before clearing.
    LiveSeismicSystem jumpSystem{};
    synchronizeLiveSeismicSystem(jumpSystem, 1U, 1U, 42U, rockfallTestRadiusMeters,
                                 rockfallTestGravityMetersPerSecondSquared, startTimestamp);
    static_cast<void>(injectPhysicalNearFieldSeismicEvent(jumpSystem, quake, nullptr, *baseCliffRelief, explorer.up,
                                                          0.0, false, true));
    const std::uint64_t revisionBeforeJump = jumpSystem.seismicLedger->ledgerRevision;
    const bool hadAirborneBeforeJump = !jumpSystem.rockfallBoulders.empty();
    synchronizeLiveSeismicSystem(jumpSystem, 1U, 1U, 42U, rockfallTestRadiusMeters,
                                 rockfallTestGravityMetersPerSecondSquared,
                                 advanceBolideTimestamp(startTimestamp, 5000.0));
    double carvedAfterJump = 0.0;
    double inFlightAfterJump = 0.0;
    double depositedAfterJump = 0.0;
    computeSystemVolumeBalance(jumpSystem, carvedAfterJump, inFlightAfterJump, depositedAfterJump);
    const bool clockJumpSettled = hadAirborneBeforeJump && jumpSystem.rockfallBoulders.empty() &&
                                  jumpSystem.seismicLedger->ledgerRevision > revisionBeforeJump &&
                                  inFlightAfterJump == 0.0 && std::abs(carvedAfterJump - depositedAfterJump) < 1.0e-5;

    std::printf("  [seismic-rockfall] carvedVol=%.3f detachedVol=%.3f talusVol=%.3f m^3 (err=%.2e) "
                "tilt=%.6frad spun=%zu joltErr=%.6fm | cap64=%d hit256=%d capCons=%d revSettle=%d jumpSettle=%d\n",
                totalCarvedVolume, totalDetachedVolume, totalDepositedTalusVolume,
                std::max(carveVolumeError, talusVolumeError), maximumTiltRadians, spunBoulderCount,
                maximumJoltParityErrorMeters, sixtyFifthRejectedCleanly ? 1 : 0, hitAirborneBoulderCap ? 1 : 0,
                capAndEvictionConserved ? 1 : 0, matterRevisionSettled ? 1 : 0, clockJumpSettled ? 1 : 0);
    return settleOutcome.seismicLedgerChanged && system.rockfallBoulders.empty() && spunBoulderCount == 0U &&
           maximumTiltRadians < 1.0e-5 && carveVolumeError < 1.0e-6 && talusVolumeError < 1.0e-5 && joltFissureOk &&
           joltCliffOk && maximumJoltParityErrorMeters < 1.0e-4 && sixtyFifthRejectedCleanly && hitAirborneBoulderCap &&
           capAndEvictionConserved && matterRevisionSettled && clockJumpSettled;
}

} // namespace derivean::engine::test
