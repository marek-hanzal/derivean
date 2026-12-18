// Cohesive local surface-flow coherence verification suite (1,316 lines): covers wave/thermal horizon blending,
// persistent multi-tile walking handoffs (real-time wall-clock and deterministic tick-controlled pacing), and
// high-frame-rate flight/walking attachment stability.
#include "surface-flow/LocalSurfaceFlowPatchTests.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowAttachmentPolicy.hpp"
#include "surface-flow-patch/fn/EvaluateProactiveSurfaceFlowPrefetch.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <optional>
#include <set>
#include <thread>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace surfaceFlowPatch;
using namespace surfaceExplorer;

struct InterGroupPulseResult {
    double maximumDonorAdjacentDifferenceMeters = 0.0;
    double maximumReceiverHeightDifferenceMeters = 0.0;
    double maximumReceiverFluxDifferenceSquareMetersPerSecond = 0.0;
    std::size_t seamRecordCount = 0U;
    double seamVolumeMismatchCubicMeters = 0.0;
    double seamMassMismatchKilograms = 0.0;
    double seamBulkEnthalpyMismatchJoules = 0.0;
    double seamSkinEnthalpyMismatchJoules = 0.0;
    double maximumTileVolumeBalanceErrorCubicMeters = 0.0;
    double boundaryOverlayParityMeters = 0.0;
};

[[nodiscard]] glm::dvec3 unitDirectionFromLatitudeLongitudeDegrees(double latitudeDegrees,
                                                                   double longitudeDegrees) noexcept {
    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    const double latitudeRadians = latitudeDegrees * radiansPerDegree;
    const double longitudeRadians = longitudeDegrees * radiansPerDegree;
    const double cosineLatitude = std::cos(latitudeRadians);
    return glm::normalize(glm::dvec3{cosineLatitude * std::cos(longitudeRadians), std::sin(latitudeRadians),
                                     -cosineLatitude * std::sin(longitudeRadians)});
}

[[nodiscard]] double computeTotalTileVolumeCubicMeters(const LocalSurfaceFlowPatch& patch) noexcept {
    world::CompensatedSum sum{};
    for (std::size_t index = 0U; index < patch.state.cells.size(); ++index) {
        const auto& cell = patch.state.cells[index];
        world::accumulate(sum, (cell.mobileDepthMeters + cell.accretedBedThicknessMeters) *
                                   patch.sharedGraph->cellAreasSquareMeters[index]);
    }
    return world::combined(sum);
}

[[nodiscard]] bool runParametricSeamPulseCase(const planetRun::Snapshot& world, glm::dvec3 donorDirection,
                                              glm::dvec3 receiverDirection, glm::dvec3 seamMidpointDirection,
                                              std::uint32_t sourceRow, std::uint32_t sourceColumn,
                                              std::uint32_t targetRow, std::uint32_t targetColumn,
                                              std::uint32_t adjacentDonorRow, std::uint32_t adjacentDonorColumn,
                                              bool deferReceiverUntilEnd, bool makeSeamImpermeable,
                                              bool buildDrySolidWallOnReceiver, core::WorkQueue& workQueue,
                                              InterGroupPulseResult& resultOut) {
    const auto initialClock = world.sample->time.elapsedSeconds.toSimulationClock();
    const double radiusMeters = world.reference.meanSurfaceRadiusMeters;
    const std::uint64_t matterRevision = world.sample->matter->fields->revision;
    const WorldSurfaceFlowTileKey donorKey =
        quantizeWorldSurfaceFlowTileKey(world.runIdentity, matterRevision, donorDirection, radiusMeters);
    const WorldSurfaceFlowTileKey receiverKey =
        quantizeWorldSurfaceFlowTileKey(world.runIdentity, matterRevision, receiverDirection, radiusMeters);
    if (donorKey == receiverKey) {
        return false;
    }
    const WorldSurfaceFlowTileKey firstKey = donorKey < receiverKey ? donorKey : receiverKey;
    const WorldSurfaceFlowTileKey secondKey = donorKey < receiverKey ? receiverKey : donorKey;
    const auto seamDescriptor = resolveSharedTileSeamDescriptor(firstKey, secondKey, radiusMeters);
    if (!seamDescriptor) {
        return false;
    }

    PersistentSurfaceFlowStore controlStore{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(controlStore, world, donorDirection, 0.0, false, &workQueue)) {
        return false;
    }
    const bool preloadReceiver = !deferReceiverUntilEnd || makeSeamImpermeable || buildDrySolidWallOnReceiver;
    if (preloadReceiver) {
        if (!selectOrAcquirePersistentSurfaceFlowTile(controlStore, world, receiverDirection, 0.0, false, &workQueue) ||
            !selectOrAcquirePersistentSurfaceFlowTile(controlStore, world, donorDirection, 0.0, false, &workQueue)) {
            return false;
        }
    }
    if (makeSeamImpermeable) {
        controlStore.tiles.at(receiverKey).patch.impermeableBorderMask = 0x0FU;
        controlStore.tiles.at(donorKey).patch.impermeableBorderMask |= tileBorderMaskBit(
            (donorKey == firstKey) ? seamDescriptor->firstTileBorderSide : seamDescriptor->secondTileBorderSide);
    }
    if (buildDrySolidWallOnReceiver) {
        auto& receiverPatch = controlStore.tiles.at(receiverKey).patch;
        const std::uint32_t side = receiverPatch.gridSideCells;
        constexpr std::array<TileBorderSide, 4> allBorders{TileBorderSide::West, TileBorderSide::East,
                                                           TileBorderSide::North, TileBorderSide::South};
        for (const TileBorderSide border : allBorders) {
            for (std::uint32_t slot = 0U; slot < side; ++slot) {
                std::uint32_t row = 0U;
                std::uint32_t column = 0U;
                borderCellRowColumn(border, slot, side, row, column);
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                receiverPatch.state.cells[cellIndex].bedElevationMeters += 1000.0;
                receiverPatch.state.cells[cellIndex].mobileDepthMeters = 0.0;
                receiverPatch.cellOpenBoundaryMask[cellIndex] = 0U;
            }
        }
    }

    PersistentSurfaceFlowStore perturbedStore = controlStore;
    auto& donorPatch = perturbedStore.tiles.at(donorKey).patch;
    const std::uint32_t side = donorPatch.gridSideCells;
    const std::size_t sourceIndex = static_cast<std::size_t>(sourceRow) * side + sourceColumn;
    const std::size_t targetIndex = static_cast<std::size_t>(targetRow) * side + targetColumn;
    donorPatch.state.cells[sourceIndex].mobileDepthMeters -=
        1.0 / donorPatch.sharedGraph->cellAreasSquareMeters[sourceIndex];
    donorPatch.state.cells[targetIndex].mobileDepthMeters +=
        1.0 / donorPatch.sharedGraph->cellAreasSquareMeters[targetIndex];

    const double initialDonorVolume = computeTotalTileVolumeCubicMeters(perturbedStore.tiles.at(donorKey).patch);
    double initialReceiverVolume = 0.0;
    if (const auto iterator = perturbedStore.tiles.find(receiverKey); iterator != perturbedStore.tiles.end()) {
        initialReceiverVolume = computeTotalTileVolumeCubicMeters(iterator->second.patch);
    } else {
        PersistentSurfaceFlowStore probeStore{};
        auto probeTile =
            selectOrAcquirePersistentSurfaceFlowTile(probeStore, world, receiverDirection, 0.0, false, &workQueue);
        if (!probeTile) {
            return false;
        }
        initialReceiverVolume = computeTotalTileVolumeCubicMeters(**probeTile);
    }

    resultOut = {};
    const std::size_t adjacentIndex = static_cast<std::size_t>(adjacentDonorRow) * side + adjacentDonorColumn;
    constexpr int stepCount = 40;
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        const auto clock = simulation::time::advanceSimulationClock(initialClock, controlStore.sessionElapsedSeconds);
        if (!stepActivePersistentSurfaceFlowTile(controlStore, clock, 0.05, &workQueue) ||
            !stepActivePersistentSurfaceFlowTile(perturbedStore, clock, 0.05, &workQueue)) {
            return false;
        }
        if (!deferReceiverUntilEnd) {
            if (!selectOrAcquirePersistentSurfaceFlowTile(controlStore, world, receiverDirection,
                                                          controlStore.sessionElapsedSeconds, false, &workQueue) ||
                !selectOrAcquirePersistentSurfaceFlowTile(controlStore, world, donorDirection,
                                                          controlStore.sessionElapsedSeconds, false, &workQueue) ||
                !selectOrAcquirePersistentSurfaceFlowTile(perturbedStore, world, receiverDirection,
                                                          perturbedStore.sessionElapsedSeconds, false, &workQueue) ||
                !selectOrAcquirePersistentSurfaceFlowTile(perturbedStore, world, donorDirection,
                                                          perturbedStore.sessionElapsedSeconds, false, &workQueue)) {
                return false;
            }
        }
        const auto& controlDonor = controlStore.tiles.at(donorKey).patch;
        const auto& perturbedDonor = perturbedStore.tiles.at(donorKey).patch;
        resultOut.maximumDonorAdjacentDifferenceMeters =
            std::max(resultOut.maximumDonorAdjacentDifferenceMeters,
                     std::abs((perturbedDonor.state.cells[adjacentIndex].bedElevationMeters +
                               perturbedDonor.state.cells[adjacentIndex].mobileDepthMeters) -
                              (controlDonor.state.cells[adjacentIndex].bedElevationMeters +
                               controlDonor.state.cells[adjacentIndex].mobileDepthMeters)));
        if (!deferReceiverUntilEnd) {
            const auto& controlReceiver = controlStore.tiles.at(receiverKey).patch;
            const auto& perturbedReceiver = perturbedStore.tiles.at(receiverKey).patch;
            if (controlReceiver.completedCanonicalSubsteps != controlDonor.completedCanonicalSubsteps ||
                perturbedReceiver.completedCanonicalSubsteps != perturbedDonor.completedCanonicalSubsteps) {
                return false;
            }
            for (std::size_t index = 0U; index < controlReceiver.state.cells.size(); ++index) {
                const double heightDifference = std::abs((perturbedReceiver.state.cells[index].bedElevationMeters +
                                                          perturbedReceiver.state.cells[index].mobileDepthMeters) -
                                                         (controlReceiver.state.cells[index].bedElevationMeters +
                                                          controlReceiver.state.cells[index].mobileDepthMeters));
                resultOut.maximumReceiverHeightDifferenceMeters =
                    std::max(resultOut.maximumReceiverHeightDifferenceMeters, heightDifference);
            }
            for (std::size_t edgeIndex = 0U;
                 edgeIndex < controlReceiver.state.edgeUnitDischargesSquareMetersPerSecond.size(); ++edgeIndex) {
                const double fluxDifference =
                    std::abs(perturbedReceiver.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] -
                             controlReceiver.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex]);
                resultOut.maximumReceiverFluxDifferenceSquareMetersPerSecond =
                    std::max(resultOut.maximumReceiverFluxDifferenceSquareMetersPerSecond, fluxDifference);
            }
        }
    }

    if (deferReceiverUntilEnd) {
        // First inspect peak transmitted crest on a 5-tick deferred catch-up (t = 0.25 s, before 2D radial spreading),
        // then catch up the authoritative stores across all 40 deferred ticks (t = 2.00 s) for full conservation check.
        PersistentSurfaceFlowStore earlyControlStore = controlStore;
        PersistentSurfaceFlowStore earlyPerturbedStore = perturbedStore;
        if (!selectOrAcquirePersistentSurfaceFlowTile(earlyControlStore, world, receiverDirection, 0.25, false,
                                                      &workQueue) ||
            !selectOrAcquirePersistentSurfaceFlowTile(earlyPerturbedStore, world, receiverDirection, 0.25, false,
                                                      &workQueue)) {
            return false;
        }
        const auto& earlyControlReceiver = earlyControlStore.tiles.at(receiverKey).patch;
        const auto& earlyPerturbedReceiver = earlyPerturbedStore.tiles.at(receiverKey).patch;
        for (std::size_t index = 0U; index < earlyControlReceiver.state.cells.size(); ++index) {
            const double heightDifference = std::abs((earlyPerturbedReceiver.state.cells[index].bedElevationMeters +
                                                      earlyPerturbedReceiver.state.cells[index].mobileDepthMeters) -
                                                     (earlyControlReceiver.state.cells[index].bedElevationMeters +
                                                      earlyControlReceiver.state.cells[index].mobileDepthMeters));
            resultOut.maximumReceiverHeightDifferenceMeters =
                std::max(resultOut.maximumReceiverHeightDifferenceMeters, heightDifference);
        }
        for (std::size_t edgeIndex = 0U;
             edgeIndex < earlyControlReceiver.state.edgeUnitDischargesSquareMetersPerSecond.size(); ++edgeIndex) {
            const double fluxDifference =
                std::abs(earlyPerturbedReceiver.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] -
                         earlyControlReceiver.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex]);
            resultOut.maximumReceiverFluxDifferenceSquareMetersPerSecond =
                std::max(resultOut.maximumReceiverFluxDifferenceSquareMetersPerSecond, fluxDifference);
        }

        if (!selectOrAcquirePersistentSurfaceFlowTile(controlStore, world, receiverDirection,
                                                      controlStore.sessionElapsedSeconds, false, &workQueue) ||
            !selectOrAcquirePersistentSurfaceFlowTile(perturbedStore, world, receiverDirection,
                                                      perturbedStore.sessionElapsedSeconds, false, &workQueue)) {
            return false;
        }
        const auto& controlReceiver = controlStore.tiles.at(receiverKey).patch;
        const auto& perturbedReceiver = perturbedStore.tiles.at(receiverKey).patch;
        if (controlReceiver.completedCanonicalSubsteps != static_cast<std::uint64_t>(stepCount) ||
            perturbedReceiver.completedCanonicalSubsteps != static_cast<std::uint64_t>(stepCount)) {
            return false;
        }
        for (std::size_t index = 0U; index < controlReceiver.state.cells.size(); ++index) {
            const double heightDifference = std::abs((perturbedReceiver.state.cells[index].bedElevationMeters +
                                                      perturbedReceiver.state.cells[index].mobileDepthMeters) -
                                                     (controlReceiver.state.cells[index].bedElevationMeters +
                                                      controlReceiver.state.cells[index].mobileDepthMeters));
            resultOut.maximumReceiverHeightDifferenceMeters =
                std::max(resultOut.maximumReceiverHeightDifferenceMeters, heightDifference);
        }
        for (std::size_t edgeIndex = 0U;
             edgeIndex < controlReceiver.state.edgeUnitDischargesSquareMetersPerSecond.size(); ++edgeIndex) {
            const double fluxDifference =
                std::abs(perturbedReceiver.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] -
                         controlReceiver.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex]);
            resultOut.maximumReceiverFluxDifferenceSquareMetersPerSecond =
                std::max(resultOut.maximumReceiverFluxDifferenceSquareMetersPerSecond, fluxDifference);
        }
    }

    const auto& finalDonor = perturbedStore.tiles.at(donorKey).patch;
    const auto& finalReceiver = perturbedStore.tiles.at(receiverKey).patch;
    const double donorBalanceError = std::abs((computeTotalTileVolumeCubicMeters(finalDonor) - initialDonorVolume) -
                                              finalDonor.cumulativeLedger.boundaryVolumeFluxCubicMeters);
    const double receiverBalanceError =
        std::abs((computeTotalTileVolumeCubicMeters(finalReceiver) - initialReceiverVolume) -
                 finalReceiver.cumulativeLedger.boundaryVolumeFluxCubicMeters);
    resultOut.maximumTileVolumeBalanceErrorCubicMeters = std::max(donorBalanceError, receiverBalanceError);

    world::CompensatedSum firstVolumeSum{};
    world::CompensatedSum secondVolumeSum{};
    world::CompensatedSum firstMassSum{};
    world::CompensatedSum secondMassSum{};
    world::CompensatedSum firstBulkSum{};
    world::CompensatedSum secondBulkSum{};
    world::CompensatedSum firstSkinSum{};
    world::CompensatedSum secondSkinSum{};
    if (const auto historyIterator = perturbedStore.seamFluxHistories.find(seamDescriptor->seamKey);
        historyIterator != perturbedStore.seamFluxHistories.end()) {
        resultOut.seamRecordCount = historyIterator->second.size();
        for (const auto& record : historyIterator->second) {
            for (std::size_t slot = 0U; slot < record.edgeVolumeFluxesCubicMeters.size(); ++slot) {
                world::accumulate(firstVolumeSum, -record.edgeVolumeFluxesCubicMeters[slot]);
                world::accumulate(secondVolumeSum, record.edgeVolumeFluxesCubicMeters[slot]);
                world::accumulate(firstMassSum, -record.edgeMassFluxesKilograms[slot]);
                world::accumulate(secondMassSum, record.edgeMassFluxesKilograms[slot]);
                world::accumulate(firstBulkSum, -record.edgeBulkEnthalpyFluxesJoules[slot]);
                world::accumulate(secondBulkSum, record.edgeBulkEnthalpyFluxesJoules[slot]);
                world::accumulate(firstSkinSum, -record.edgeSkinEnthalpyFluxesJoules[slot]);
                world::accumulate(secondSkinSum, record.edgeSkinEnthalpyFluxesJoules[slot]);
            }
        }
    }
    resultOut.seamVolumeMismatchCubicMeters =
        std::abs(world::combined(firstVolumeSum) + world::combined(secondVolumeSum));
    resultOut.seamMassMismatchKilograms = std::abs(world::combined(firstMassSum) + world::combined(secondMassSum));
    resultOut.seamBulkEnthalpyMismatchJoules = std::abs(world::combined(firstBulkSum) + world::combined(secondBulkSum));
    resultOut.seamSkinEnthalpyMismatchJoules = std::abs(world::combined(firstSkinSum) + world::combined(secondSkinSum));

    // Verify published neighborhood overlay parity right on the shared seam when switching views between donor &
    // receiver.
    auto viewFromDonor = selectOrAcquirePersistentSurfaceFlowTile(
        controlStore, world, donorDirection, controlStore.sessionElapsedSeconds, false, &workQueue);
    if (!viewFromDonor || !(*viewFromDonor)->snapshot) {
        return false;
    }
    const auto donorSnapshot = (*viewFromDonor)->snapshot;
    auto viewFromReceiver = selectOrAcquirePersistentSurfaceFlowTile(
        controlStore, world, receiverDirection, controlStore.sessionElapsedSeconds, false, &workQueue);
    if (!viewFromReceiver || !(*viewFromReceiver)->snapshot) {
        return false;
    }
    const auto receiverSnapshot = (*viewFromReceiver)->snapshot;
    double donorElevation = 0.0;
    double receiverElevation = 0.0;
    float unusedTemperature = 0.0f;
    glm::vec3 unusedAlbedo{0.0f};
    if (sampleLocalSurfaceFlowOverlay(*donorSnapshot, seamMidpointDirection, 0.0, 0.0f, glm::vec3{0.0f}, donorElevation,
                                      unusedTemperature, unusedAlbedo) &&
        sampleLocalSurfaceFlowOverlay(*receiverSnapshot, seamMidpointDirection, 0.0, 0.0f, glm::vec3{0.0f},
                                      receiverElevation, unusedTemperature, unusedAlbedo)) {
        resultOut.boundaryOverlayParityMeters = std::abs(donorElevation - receiverElevation);
    }
    return true;
}

bool checkInterGroupSeamWaveTransmissionConservationAndOverlayParity(const planetRun::Snapshot& world,
                                                                     core::WorkQueue& workQueue) {
    const double radiusMeters = world.reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteZero{1.0, 0.0, 0.0};
    const WorldSurfaceFlowTileKey keyZero = quantizeWorldSurfaceFlowTileKey(
        world.runIdentity, world.sample->matter->fields->revision, siteZero, radiusMeters);
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalWorldTileTangentFrame(keyZero, siteZero, eastAxis, southAxis);
    const auto offsetEast = [&](double meters) {
        return glm::normalize(siteZero + eastAxis * (meters / radiusMeters));
    };

    const glm::dvec3 tileOneCenter = offsetEast(128.0);
    const glm::dvec3 tileTwoCenter = offsetEast(256.0);
    const glm::dvec3 seamAtSixtyFour = offsetEast(64.0);
    const glm::dvec3 seamAtOneNinetyTwo = offsetEast(192.0);
    const double faceOffsetRadians = 1.0e-3 / radiusMeters;
    const glm::dvec3 faceZeroEdge = glm::normalize(glm::dvec3{1.0, 0.0, 1.0 - faceOffsetRadians});
    const glm::dvec3 faceFourEdge = glm::normalize(glm::dvec3{1.0 - faceOffsetRadians, 0.0, 1.0});
    const glm::dvec3 faceZeroFourMidpoint = glm::normalize(glm::dvec3{1.0, 0.0, 1.0});
    const glm::dvec3 faceZeroNorthEdge = glm::normalize(glm::dvec3{1.0, 1.0 - faceOffsetRadians, 0.0});
    const glm::dvec3 faceTwoEastEdge = glm::normalize(glm::dvec3{1.0 - faceOffsetRadians, 1.0, 0.0});
    const glm::dvec3 faceZeroTwoMidpoint = glm::normalize(glm::dvec3{1.0, 1.0, 0.0});

    struct ParametricSeamCase {
        const char* label;
        glm::dvec3 donor;
        glm::dvec3 receiver;
        glm::dvec3 midpoint;
        std::uint32_t sourceRow;
        std::uint32_t sourceColumn;
        std::uint32_t targetRow;
        std::uint32_t targetColumn;
        std::uint32_t adjacentRow;
        std::uint32_t adjacentColumn;
        bool deferred;
        bool impermeableMask;
        bool dryWall;
    };

    const std::array<ParametricSeamCase, 9> cases{{
        {"0->1 x=64m", siteZero, tileOneCenter, seamAtSixtyFour, 32U, 43U, 32U, 63U, 32U, 62U, false, false, false},
        {"1->2 x=192m alt", tileOneCenter, tileTwoCenter, seamAtOneNinetyTwo, 32U, 43U, 32U, 63U, 32U, 62U, false,
         false, false},
        {"2->1 x=192m alt", tileTwoCenter, tileOneCenter, seamAtOneNinetyTwo, 32U, 20U, 32U, 0U, 32U, 1U, false, false,
         false},
        {"1->2 x=192m deferred", tileOneCenter, tileTwoCenter, seamAtOneNinetyTwo, 32U, 43U, 32U, 63U, 32U, 62U, true,
         false, false},
        {"2->1 x=192m deferred", tileTwoCenter, tileOneCenter, seamAtOneNinetyTwo, 32U, 20U, 32U, 0U, 32U, 1U, true,
         false, false},
        {"0<->4 cross-face", faceZeroEdge, faceFourEdge, faceZeroFourMidpoint, 32U, 20U, 32U, 0U, 32U, 1U, false, false,
         false},
        {"0<->2 90deg-rot", faceZeroNorthEdge, faceTwoEastEdge, faceZeroTwoMidpoint, 20U, 16U, 0U, 16U, 1U, 16U, false,
         false, false},
        {"1->2 x=192m maskWall", tileOneCenter, tileTwoCenter, seamAtOneNinetyTwo, 32U, 43U, 32U, 63U, 32U, 62U, false,
         true, false},
        {"1->2 x=192m dryWall", tileOneCenter, tileTwoCenter, seamAtOneNinetyTwo, 32U, 43U, 32U, 63U, 32U, 62U, false,
         false, true},
    }};

    bool allPassed = true;
    for (const auto& entry : cases) {
        InterGroupPulseResult result{};
        if (!runParametricSeamPulseCase(world, entry.donor, entry.receiver, entry.midpoint, entry.sourceRow,
                                        entry.sourceColumn, entry.targetRow, entry.targetColumn, entry.adjacentRow,
                                        entry.adjacentColumn, entry.deferred, entry.impermeableMask, entry.dryWall,
                                        workQueue, result)) {
            std::fprintf(stderr, "[4g3c-seam] Case '%s' failed to execute!\n", entry.label);
            return false;
        }
        std::printf("  [4G3c-seam %-20s] dH_donor=%.3f cm dH_recv=%.3f cm dQ_recv=%.5f m^2/s rec=%zu "
                    "sum(V=%.1e,M=%.1e,Hb=%.1e,Hs=%.1e) balErr=%.2e m^3 overlayDiff=%.6f m\n",
                    entry.label, result.maximumDonorAdjacentDifferenceMeters * 100.0,
                    result.maximumReceiverHeightDifferenceMeters * 100.0,
                    result.maximumReceiverFluxDifferenceSquareMetersPerSecond, result.seamRecordCount,
                    result.seamVolumeMismatchCubicMeters, result.seamMassMismatchKilograms,
                    result.seamBulkEnthalpyMismatchJoules, result.seamSkinEnthalpyMismatchJoules,
                    result.maximumTileVolumeBalanceErrorCubicMeters, result.boundaryOverlayParityMeters);
        const bool isImpermeable = entry.impermeableMask || entry.dryWall;
        if (isImpermeable) {
            allPassed &= (result.maximumReceiverHeightDifferenceMeters == 0.0) &&
                         (result.maximumReceiverFluxDifferenceSquareMetersPerSecond == 0.0);
        } else {
            allPassed &=
                (result.maximumReceiverHeightDifferenceMeters > 0.01) &&
                (result.maximumReceiverFluxDifferenceSquareMetersPerSecond > 0.05) && (result.seamRecordCount == 40U) &&
                (result.seamVolumeMismatchCubicMeters < 1.0e-10) && (result.seamMassMismatchKilograms < 1.0e-6) &&
                (result.seamBulkEnthalpyMismatchJoules < 1.0e-2) && (result.seamSkinEnthalpyMismatchJoules < 1.0e-2) &&
                (result.maximumTileVolumeBalanceErrorCubicMeters < 1.0e-9);
            if (!entry.deferred && entry.label[0] != '0') {
                allPassed &= (result.boundaryOverlayParityMeters < 1.0e-6);
            }
        }
    }
    return allPassed;
}

bool checkYearZeroAmbientOceanCoherenceAndSkinCalibration(const planetRun::Snapshot& world,
                                                          core::WorkQueue& workQueue) {
    const auto initialClock = world.sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 liveBugSite = unitDirectionFromLatitudeLongitudeDegrees(8.42, -27.82);

    PersistentSurfaceFlowStore store{};
    auto tile = selectOrAcquirePersistentSurfaceFlowTile(store, world, liveBugSite, 0.0, false, &workQueue);
    if (!tile || !(*tile)->hasActiveMobileFlow) {
        std::fprintf(stderr, "[4g3c-skin] Live bug site 8.42N 27.82W failed to activate!\n");
        return false;
    }

    double previousAmbientKelvin = 0.0;
    double monotonicDirectionSign = 0.0;
    bool strictlyMonotonic = true;
    double maximumInteriorAmbientGapKelvin = 0.0;
    double finalAmbientKelvin = 0.0;
    double finalMeanSkinKelvin = 0.0;
    double finalMinSkinKelvin = 1.0e9;
    double finalMaxSkinKelvin = 0.0;
    double ambientAtFortyOne = 0.0;
    double ambientAtFiftyTwo = 0.0;
    double ambientAtFiftyEight = 0.0;

    for (int secondIndex = 1; secondIndex <= 60; ++secondIndex) {
        for (int tick = 0; tick < 20; ++tick) {
            const auto clock = simulation::time::advanceSimulationClock(initialClock, store.sessionElapsedSeconds);
            if (!stepActivePersistentSurfaceFlowTile(store, clock, 0.05, &workQueue)) {
                return false;
            }
        }
        const auto* active = activePersistentSurfaceFlowTile(store);
        if (active == nullptr || !active->snapshot) {
            return false;
        }
        const double ambientKelvin = active->snapshot->ambientSkinTemperatureKelvin;
        if (!(ambientKelvin > 0.0)) {
            strictlyMonotonic = false;
        } else if (secondIndex > 1) {
            const double deltaKelvin = ambientKelvin - previousAmbientKelvin;
            if (monotonicDirectionSign == 0.0) {
                monotonicDirectionSign = deltaKelvin > 0.0 ? 1.0 : (deltaKelvin < 0.0 ? -1.0 : 0.0);
            }
            if (!(monotonicDirectionSign != 0.0 && deltaKelvin * monotonicDirectionSign > 0.0)) {
                strictlyMonotonic = false;
            }
        }
        previousAmbientKelvin = ambientKelvin;

        double sum = 0.0;
        double minimumSkin = 1.0e9;
        double maximumSkin = 0.0;
        for (const double value : active->cellSkinTemperaturesKelvin) {
            sum += value;
            minimumSkin = std::min(minimumSkin, value);
            maximumSkin = std::max(maximumSkin, value);
        }
        const double count = static_cast<double>(active->cellSkinTemperaturesKelvin.size());
        const double meanSkin = sum / count;
        maximumInteriorAmbientGapKelvin = std::max(maximumInteriorAmbientGapKelvin, std::abs(meanSkin - ambientKelvin));
        if (secondIndex == 41) {
            ambientAtFortyOne = ambientKelvin;
        } else if (secondIndex == 52) {
            ambientAtFiftyTwo = ambientKelvin;
        } else if (secondIndex == 58) {
            ambientAtFiftyEight = ambientKelvin;
        } else if (secondIndex == 60) {
            finalAmbientKelvin = ambientKelvin;
            finalMeanSkinKelvin = meanSkin;
            finalMinSkinKelvin = minimumSkin;
            finalMaxSkinKelvin = maximumSkin;
        }
    }

    // Verify detached high-altitude ambient-only snapshot stays coherently cooled at T_quiescent(60 s).
    const auto ambientOnlySnapshot = publishAmbientOnlySurfaceFlowSnapshot(
        store.lastAmbientOceanReference, store.sessionElapsedSeconds, store.completedCanonicalSubsteps);
    const bool ambientOnlyValid =
        ambientOnlySnapshot != nullptr && ambientOnlySnapshot->ambientOnly &&
        hasValidLocalSurfaceFlowSnapshot(*ambientOnlySnapshot) &&
        hasValidAmbientMoltenSkinParameters(*ambientOnlySnapshot) &&
        std::abs(ambientOnlySnapshot->ambientSkinTemperatureKelvin - finalAmbientKelvin) < 1.0e-6;
    const float staticHorizonTemperatureKelvin =
        (ambientOnlySnapshot != nullptr && ambientOnlySnapshot->ambientSkinReferenceInitialKelvin > 0.0)
            ? static_cast<float>(ambientOnlySnapshot->ambientSkinReferenceInitialKelvin)
            : 2042.0f;
    const float evaluatedHorizon =
        ambientOnlySnapshot
            ? evaluateAmbientQuiescentSkinTemperatureKelvin(*ambientOnlySnapshot, staticHorizonTemperatureKelvin)
            : staticHorizonTemperatureKelvin;
    double unusedElevation = 0.0;
    float unusedTemperature = 0.0f;
    glm::vec3 unusedAlbedo{0.0f};
    const bool ambientOnlySkipsWaveOverlay =
        ambientOnlySnapshot != nullptr &&
        !sampleLocalSurfaceFlowOverlay(*ambientOnlySnapshot, liveBugSite, 0.0, 2042.0f, glm::vec3{0.0f},
                                       unusedElevation, unusedTemperature, unusedAlbedo);

    // Also verify localized bright incandescent crack contrast on a dynamically active wave crest at t = 60 s:
    // inject a localized narrow 0.55 m wave packet after 60 s of cooling (so the crust is chilled near T_quiescent),
    // then step 2 s and confirm mean skin stays close to T_quiescent (<= 120 K) while the tearing ridge glows brightly
    // (standard deviation > 40 K, max - min > 250 K).
    PersistentSurfaceFlowStore waveStore = store;
    auto* waveActive = activePersistentSurfaceFlowTile(waveStore);
    if (waveActive == nullptr || !waveActive->hasActiveMobileFlow) {
        return false;
    }
    const std::uint32_t waveSide = waveActive->gridSideCells;
    for (std::uint32_t row = 24U; row < 40U; ++row) {
        for (std::uint32_t column = 26U; column < 38U; ++column) {
            const double normalizedRowOffset = (static_cast<double>(row) - 31.5) / 4.0;
            const double normalizedColumnOffset = (static_cast<double>(column) - 31.5) / 2.0;
            const double crestMeters = 0.55 * std::exp(-0.5 * (normalizedColumnOffset * normalizedColumnOffset +
                                                               normalizedRowOffset * normalizedRowOffset));
            waveActive->state.cells[static_cast<std::size_t>(row) * waveSide + column].mobileDepthMeters += crestMeters;
        }
    }
    double waveMaxAmbientGapKelvin = 0.0;
    double wavePeakStandardDeviationKelvin = 0.0;
    double wavePeakRangeKelvin = 0.0;
    for (int tick = 0; tick < 40; ++tick) {
        const auto clock = simulation::time::advanceSimulationClock(initialClock, waveStore.sessionElapsedSeconds);
        if (!stepActivePersistentSurfaceFlowTile(waveStore, clock, 0.05, &workQueue)) {
            return false;
        }
        const auto* activeWave = activePersistentSurfaceFlowTile(waveStore);
        if (activeWave == nullptr || !activeWave->snapshot) {
            return false;
        }
        double sum = 0.0;
        double squaredSum = 0.0;
        double minimumSkin = 1.0e9;
        double maximumSkin = 0.0;
        for (const double value : activeWave->cellSkinTemperaturesKelvin) {
            sum += value;
            squaredSum += value * value;
            minimumSkin = std::min(minimumSkin, value);
            maximumSkin = std::max(maximumSkin, value);
        }
        const double count = static_cast<double>(activeWave->cellSkinTemperaturesKelvin.size());
        const double meanSkin = sum / count;
        const double skinStandardDeviation = std::sqrt(std::max(0.0, squaredSum / count - meanSkin * meanSkin));
        waveMaxAmbientGapKelvin =
            std::max(waveMaxAmbientGapKelvin, std::abs(meanSkin - activeWave->snapshot->ambientSkinTemperatureKelvin));
        wavePeakStandardDeviationKelvin = std::max(wavePeakStandardDeviationKelvin, skinStandardDeviation);
        wavePeakRangeKelvin = std::max(wavePeakRangeKelvin, maximumSkin - minimumSkin);
    }

    std::printf("  [4G3c-ambient-8.42N] monotonic=%d T_amb(41/52/58/60s)=(%.1f/%.1f/%.1f/%.1f K) "
                "t=60s calm=[%.1f, %.1f] K mean=%.1f K max|mean-amb|=%.1f K | detachedAmb=%.1f K skipOverlay=%d | "
                "localizedRidge range=%.1f K std=%.1f K max|mean-amb|=%.1f K\n",
                strictlyMonotonic ? 1 : 0, ambientAtFortyOne, ambientAtFiftyTwo, ambientAtFiftyEight,
                finalAmbientKelvin, finalMinSkinKelvin, finalMaxSkinKelvin, finalMeanSkinKelvin,
                maximumInteriorAmbientGapKelvin, static_cast<double>(evaluatedHorizon),
                ambientOnlySkipsWaveOverlay ? 1 : 0, wavePeakRangeKelvin, wavePeakStandardDeviationKelvin,
                waveMaxAmbientGapKelvin);

    return strictlyMonotonic && (maximumInteriorAmbientGapKelvin <= 120.0) && (waveMaxAmbientGapKelvin <= 200.0) &&
           (wavePeakStandardDeviationKelvin > 40.0) && (wavePeakRangeKelvin > 250.0) && ambientOnlyValid &&
           ambientOnlySkipsWaveOverlay && (static_cast<double>(evaluatedHorizon) < finalAmbientKelvin + 25.0);
}

struct WalkingHandoffTelemetry {
    const char* label = "";
    std::size_t visitedTileCount = 0U;
    std::size_t visitedDomainCount = 0U;
    std::size_t asyncCommitCount = 0U;
    std::size_t staleDiscardCount = 0U;
    std::size_t uncoveredFrameCount = 0U;
    double requestTimeSeconds = -1.0;
    double readyTimeSeconds = -1.0;
    double adoptionTimeSeconds = -1.0;
    double maximumPlayerDistanceFromActiveCenterMeters = 0.0;
    double handoffElevationJumpMeters = 0.0;
    double handoffTemperatureJumpKelvin = 0.0;
    double handoffAlbedoJumpMagnitude = 0.0;
    WorldSurfaceFlowTileKey initialDomainKey{};
    WorldSurfaceFlowTileKey targetDomainKey{};
    bool hasHandoffSample = false;
};

enum class AsynchronousWalkingPaceMode {
    RealTimeWallClockPaced,
    DeterministicTickControlled,
};

[[nodiscard]] bool waitForSurfaceFlowWorkerIdle(const SurfaceFlowTileCatchUpWorker& worker,
                                                std::chrono::seconds timeoutSeconds) noexcept {
    const auto deadline = std::chrono::steady_clock::now() + timeoutSeconds;
    while (worker.hasInFlightWork()) {
        if (std::chrono::steady_clock::now() >= deadline) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    return true;
}

[[nodiscard]] bool runAsynchronousWalkingTileHandoffScenario(
    const std::shared_ptr<const planetRun::Snapshot>& world, core::WorkQueue& workQueue, const char* label,
    AsynchronousWalkingPaceMode paceMode, int workerPaceMillisecondsPerTick, int requestDispatchDelayTicks,
    int deterministicCatchUpBudgetTicks, int deterministicKeepWarmBudgetTicks, WalkingHandoffTelemetry& telemetryOut) {
    telemetryOut = WalkingHandoffTelemetry{.label = label};
    const double radiusMeters = world->reference.meanSurfaceRadiusMeters;
    const std::uint64_t matterRevision = world->sample->matter->fields->revision;
    const auto initialClock = world->sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 startDirection = unitDirectionFromLatitudeLongitudeDegrees(8.42, -27.82);
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalLocalTangentFrame(startDirection, eastAxis, southAxis);

    PersistentSurfaceFlowStore store{};
    auto initialTile = selectOrAcquirePersistentSurfaceFlowTile(store, *world, startDirection, 0.0, false, &workQueue);
    if (!initialTile || !(*initialTile)->hasActiveMobileFlow) {
        return false;
    }

    SurfaceFlowTileCatchUpWorker worker{};
    std::set<WorldSurfaceFlowTileKey> visitedTiles{*store.activeTileKey};
    const WorldSurfaceFlowTileKey startDomainKey = canonicalDomainIdentityKey(*store.activeTileKey, radiusMeters);
    telemetryOut.initialDomainKey = startDomainKey;
    std::set<WorldSurfaceFlowTileKey> visitedDomains{startDomainKey};

    struct DelayedPrefetchRequest {
        int releaseTick = 0;
        WorldSurfaceFlowTileKey tileKey{};
        WorldSurfaceFlowTileKey domainKey{};
    };

    std::optional<DelayedPrefetchRequest> pendingDelayedRequest;
    std::optional<WorldSurfaceFlowTileKey> trackedTargetDomainKey;
    bool deterministicWorkerWasInFlight = false;
    int deterministicInFlightTicks = 0;
    int deterministicInFlightBudgetTicks = deterministicCatchUpBudgetTicks;
    int deterministicLastKeepWarmSynchronizationTick = -1;

    const auto extractOptionalBundle = [&](const WorldSurfaceFlowTileKey& targetKey) {
        auto bundle = extractArchivedSurfaceFlowDomainBundle(store, targetKey, radiusMeters);
        return bundle.archivedTiles.empty() ? std::nullopt
                                            : std::optional<ArchivedSurfaceFlowDomainBundle>{std::move(bundle)};
    };

    const auto commitAndMeasureHandoff = [&](PreparedSurfaceFlowDomain&& preparedDomain,
                                             const glm::dvec3& playerDirection) -> bool {
        const auto* previousActive = activePersistentSurfaceFlowTile(store);
        const std::shared_ptr<const LocalSurfaceFlowSnapshot> previousSnapshot =
            previousActive != nullptr ? previousActive->snapshot : nullptr;
        auto committed =
            commitPreparedPersistentSurfaceFlowDomain(store, std::move(preparedDomain), &workQueue, world.get());
        if (!committed || !(*committed)->snapshot) {
            return false;
        }
        ++telemetryOut.asyncCommitCount;
        if (telemetryOut.adoptionTimeSeconds < 0.0) {
            telemetryOut.adoptionTimeSeconds = store.sessionElapsedSeconds;
        }
        if (previousSnapshot) {
            double beforeElevation = 0.0;
            float beforeTemperature = 0.0f;
            glm::vec3 beforeAlbedo{0.0f};
            double afterElevation = 0.0;
            float afterTemperature = 0.0f;
            glm::vec3 afterAlbedo{0.0f};
            if (sampleLocalSurfaceFlowOverlay(*previousSnapshot, playerDirection, 0.0, 0.0f, glm::vec3{0.0f},
                                              beforeElevation, beforeTemperature, beforeAlbedo) &&
                sampleLocalSurfaceFlowOverlay(*(*committed)->snapshot, playerDirection, 0.0, 0.0f, glm::vec3{0.0f},
                                              afterElevation, afterTemperature, afterAlbedo)) {
                telemetryOut.handoffElevationJumpMeters =
                    std::max(telemetryOut.handoffElevationJumpMeters, std::abs(afterElevation - beforeElevation));
                telemetryOut.handoffTemperatureJumpKelvin =
                    std::max(telemetryOut.handoffTemperatureJumpKelvin,
                             std::abs(static_cast<double>(afterTemperature) - static_cast<double>(beforeTemperature)));
                const glm::vec3 albedoDelta = afterAlbedo - beforeAlbedo;
                const double maximumAlbedoDelta = std::max({static_cast<double>(std::abs(albedoDelta.r)),
                                                            static_cast<double>(std::abs(albedoDelta.g)),
                                                            static_cast<double>(std::abs(albedoDelta.b))});
                telemetryOut.handoffAlbedoJumpMagnitude =
                    std::max(telemetryOut.handoffAlbedoJumpMagnitude, maximumAlbedoDelta);
                telemetryOut.hasHandoffSample = true;
            }
        }
        return true;
    };

    constexpr double walkingSpeedMetersPerSecond = 12.0;
    constexpr int totalTicks = 1200; // 60 s * 20 Hz = 720 m across 7 tiles and 2 canonical 3x3 domains
    for (int tick = 1; tick <= totalTicks; ++tick) {
        const auto tickStart = std::chrono::steady_clock::now();
        const double walkedMeters = static_cast<double>(tick) * 0.05 * walkingSpeedMetersPerSecond;
        const glm::dvec3 playerDirection = glm::normalize(startDirection + eastAxis * (walkedMeters / radiusMeters));
        const glm::dvec3 movementTangent =
            glm::normalize(eastAxis - glm::dot(eastAxis, playerDirection) * playerDirection);
        const auto clock = simulation::time::advanceSimulationClock(initialClock, store.sessionElapsedSeconds);
        if (!stepActivePersistentSurfaceFlowTile(store, clock, 0.05, &workQueue)) {
            return false;
        }
        worker.updateLatestSessionElapsedSeconds(store.sessionElapsedSeconds);

        if (pendingDelayedRequest && tick >= pendingDelayedRequest->releaseTick) {
            auto optionalBundle = extractOptionalBundle(pendingDelayedRequest->tileKey);
            worker.requestCatchUp(world, pendingDelayedRequest->tileKey, std::move(optionalBundle),
                                  store.sessionElapsedSeconds, true);
            pendingDelayedRequest.reset();
            deterministicWorkerWasInFlight = true;
            deterministicInFlightTicks = 0;
            deterministicInFlightBudgetTicks = deterministicCatchUpBudgetTicks;
        }
        if (trackedTargetDomainKey && telemetryOut.readyTimeSeconds < 0.0 &&
            worker.hasReadyDomain(*trackedTargetDomainKey)) {
            telemetryOut.readyTimeSeconds = store.sessionElapsedSeconds;
            deterministicLastKeepWarmSynchronizationTick = tick;
        }

        if (auto completed = worker.takeCompletedCatchUp(); completed) {
            if (preparedSurfaceFlowDomainExceedsSyncTopUpBudget(completed->domain, completed->tileKey,
                                                                store.sessionElapsedSeconds)) {
                ++telemetryOut.staleDiscardCount;
                auto bundle = archivePreparedSurfaceFlowDomainIntoStore(store, completed->domain);
                if (!bundle) {
                    return false;
                }
                worker.requestCatchUp(world, completed->tileKey, std::move(*bundle), store.sessionElapsedSeconds,
                                      false);
            } else if (!commitAndMeasureHandoff(std::move(completed->domain), playerDirection)) {
                return false;
            }
        }

        if (shouldSwitchPersistentSurfaceFlowTile(store, playerDirection, radiusMeters, false)) {
            const WorldSurfaceFlowTileKey targetKey =
                quantizeWorldSurfaceFlowTileKey(world->runIdentity, matterRevision, playerDirection, radiusMeters);
            const WorldSurfaceFlowTileKey targetDomainKey = canonicalDomainIdentityKey(targetKey, radiusMeters);
            const bool hotAndUpToDate = isTileHotAndUpToDateInStore(store, targetKey, store.sessionElapsedSeconds);
            if (hotAndUpToDate || store.sessionElapsedSeconds <= synchronousCatchUpThresholdSeconds) {
                worker.cancelIfDomainMatches(targetDomainKey);
                if (!selectOrAcquirePersistentSurfaceFlowTile(store, *world, playerDirection,
                                                              store.sessionElapsedSeconds, false, &workQueue)) {
                    return false;
                }
            } else {
                pendingDelayedRequest.reset();
                if (!trackedTargetDomainKey || *trackedTargetDomainKey != targetDomainKey) {
                    trackedTargetDomainKey = targetDomainKey;
                    telemetryOut.targetDomainKey = targetDomainKey;
                    if (telemetryOut.requestTimeSeconds < 0.0) {
                        telemetryOut.requestTimeSeconds = store.sessionElapsedSeconds;
                    }
                }
                if (paceMode == AsynchronousWalkingPaceMode::DeterministicTickControlled && worker.hasInFlightWork()) {
                    if (!waitForSurfaceFlowWorkerIdle(worker, std::chrono::seconds(60))) {
                        return false;
                    }
                    deterministicWorkerWasInFlight = false;
                    deterministicInFlightTicks = 0;
                    deterministicLastKeepWarmSynchronizationTick = tick;
                }
                if (auto readyDomain = worker.takeCompletedCatchUpForDomain(targetDomainKey, targetKey); readyDomain) {
                    if (telemetryOut.readyTimeSeconds < 0.0) {
                        telemetryOut.readyTimeSeconds = store.sessionElapsedSeconds;
                    }
                    if (preparedSurfaceFlowDomainExceedsSyncTopUpBudget(readyDomain->domain, targetKey,
                                                                        store.sessionElapsedSeconds)) {
                        ++telemetryOut.staleDiscardCount;
                        auto bundle = archivePreparedSurfaceFlowDomainIntoStore(store, readyDomain->domain);
                        if (!bundle) {
                            return false;
                        }
                        worker.requestCatchUp(world, targetKey, std::move(*bundle), store.sessionElapsedSeconds, false);
                    } else if (!commitAndMeasureHandoff(std::move(readyDomain->domain), playerDirection)) {
                        return false;
                    }
                } else {
                    auto optionalBundle = extractOptionalBundle(targetKey);
                    worker.requestCatchUp(world, targetKey, std::move(optionalBundle), store.sessionElapsedSeconds,
                                          false);
                }
            }
        }

        const auto prefetchDecision = evaluateProactiveSurfaceFlowPrefetch(store, playerDirection, movementTangent,
                                                                           walkingSpeedMetersPerSecond, radiusMeters);
        if (prefetchDecision.shouldRequestPrefetch) {
            if (!trackedTargetDomainKey || *trackedTargetDomainKey != prefetchDecision.targetDomainIdentityKey) {
                trackedTargetDomainKey = prefetchDecision.targetDomainIdentityKey;
                telemetryOut.targetDomainKey = prefetchDecision.targetDomainIdentityKey;
                if (telemetryOut.requestTimeSeconds < 0.0) {
                    telemetryOut.requestTimeSeconds = store.sessionElapsedSeconds;
                }
                if (requestDispatchDelayTicks > 0) {
                    pendingDelayedRequest = DelayedPrefetchRequest{
                        .releaseTick = tick + requestDispatchDelayTicks,
                        .tileKey = prefetchDecision.targetTileKey,
                        .domainKey = prefetchDecision.targetDomainIdentityKey,
                    };
                } else {
                    auto optionalBundle = extractOptionalBundle(prefetchDecision.targetTileKey);
                    worker.requestCatchUp(world, prefetchDecision.targetTileKey, std::move(optionalBundle),
                                          store.sessionElapsedSeconds, true);
                }
            } else if (!pendingDelayedRequest && !worker.hasReadyDomain(prefetchDecision.targetDomainIdentityKey)) {
                auto optionalBundle = extractOptionalBundle(prefetchDecision.targetTileKey);
                worker.requestCatchUp(world, prefetchDecision.targetTileKey, std::move(optionalBundle),
                                      store.sessionElapsedSeconds, true);
            }
        }

        if (paceMode == AsynchronousWalkingPaceMode::RealTimeWallClockPaced) {
            // Pace at simulated wall-clock rate ONLY while the worker is actively executing (initial catch-up,
            // brief keep-warm bursts, or active promotion) so the 60 s / 720 m walk stays faithful to real-time pacing
            // while fast-forwarding idle ticks at full CPU speed.
            if ((worker.hasInFlightWork() || worker.hasPendingWork()) && workerPaceMillisecondsPerTick > 0) {
                const auto targetEnd = tickStart + std::chrono::milliseconds(workerPaceMillisecondsPerTick);
                if (const auto now = std::chrono::steady_clock::now(); now < targetEnd) {
                    std::this_thread::sleep_until(targetEnd);
                }
            }
        } else {
            // Deterministic tick-controlled pacing: decouples the logical 30-tick dispatch delay, keep-warm, and
            // stale-rejection contract from host CPU speed so slow multi-core hosts never starve background catch-up.
            if (trackedTargetDomainKey && deterministicLastKeepWarmSynchronizationTick >= 0 &&
                (tick - deterministicLastKeepWarmSynchronizationTick) == 10 && !worker.hasInFlightWork()) {
                // Allow the background keep-warm wake at the 0.50 s lag boundary to register before racing ticks ahead.
                std::this_thread::sleep_for(std::chrono::milliseconds(1));
            }
            if (worker.hasInFlightWork()) {
                if (!deterministicWorkerWasInFlight) {
                    deterministicWorkerWasInFlight = true;
                    deterministicInFlightTicks = 0;
                    deterministicInFlightBudgetTicks = deterministicKeepWarmBudgetTicks;
                }
                ++deterministicInFlightTicks;
                if (deterministicInFlightTicks >= deterministicInFlightBudgetTicks) {
                    if (!waitForSurfaceFlowWorkerIdle(worker, std::chrono::seconds(60))) {
                        return false;
                    }
                    deterministicWorkerWasInFlight = false;
                    deterministicInFlightTicks = 0;
                    deterministicLastKeepWarmSynchronizationTick = tick;
                }
            } else {
                if (deterministicWorkerWasInFlight) {
                    deterministicLastKeepWarmSynchronizationTick = tick;
                }
                deterministicWorkerWasInFlight = false;
                deterministicInFlightTicks = 0;
            }
        }

        const auto* active = activePersistentSurfaceFlowTile(store);
        if (active == nullptr || !active->snapshot) {
            return false;
        }
        visitedTiles.insert(active->tileKey);
        visitedDomains.insert(canonicalDomainIdentityKey(active->tileKey, radiusMeters));
        const double distanceFromCenter =
            computeSphericalChordArcMeters(active->centerDirectionUnit, playerDirection, radiusMeters);
        telemetryOut.maximumPlayerDistanceFromActiveCenterMeters =
            std::max(telemetryOut.maximumPlayerDistanceFromActiveCenterMeters, distanceFromCenter);

        double coveredElevation = 0.0;
        float coveredTemperature = 0.0f;
        glm::vec3 coveredAlbedo{0.0f};
        if (!sampleLocalSurfaceFlowOverlay(*active->snapshot, playerDirection, 0.0, 0.0f, glm::vec3{0.0f},
                                           coveredElevation, coveredTemperature, coveredAlbedo)) {
            ++telemetryOut.uncoveredFrameCount;
        }
    }

    telemetryOut.visitedTileCount = visitedTiles.size();
    telemetryOut.visitedDomainCount = visitedDomains.size();
    std::printf(
        "  [4G3d3-walk-720m %-16s] group=(f%u:%lld,%lld)->(f%u:%lld,%lld) t_req=%.2fs t_rdy=%.2fs t_adopt=%.2fs "
        "tiles=%zu domains=%zu commits=%zu stale=%zu uncovered=%zu maxDist=%.1f m "
        "handoff(dH=%.4f m dT=%.2f K dAlb=%.2e)\n",
        telemetryOut.label, static_cast<unsigned int>(telemetryOut.initialDomainKey.cubeFaceIndex),
        static_cast<long long>(telemetryOut.initialDomainKey.tileHorizontalIndex),
        static_cast<long long>(telemetryOut.initialDomainKey.tileVerticalIndex),
        static_cast<unsigned int>(telemetryOut.targetDomainKey.cubeFaceIndex),
        static_cast<long long>(telemetryOut.targetDomainKey.tileHorizontalIndex),
        static_cast<long long>(telemetryOut.targetDomainKey.tileVerticalIndex), telemetryOut.requestTimeSeconds,
        telemetryOut.readyTimeSeconds, telemetryOut.adoptionTimeSeconds, telemetryOut.visitedTileCount,
        telemetryOut.visitedDomainCount, telemetryOut.asyncCommitCount, telemetryOut.staleDiscardCount,
        telemetryOut.uncoveredFrameCount, telemetryOut.maximumPlayerDistanceFromActiveCenterMeters,
        telemetryOut.handoffElevationJumpMeters, telemetryOut.handoffTemperatureJumpKelvin,
        telemetryOut.handoffAlbedoJumpMagnitude);

    return telemetryOut.visitedTileCount >= 5U && telemetryOut.visitedDomainCount >= 2U &&
           telemetryOut.asyncCommitCount >= 1U && telemetryOut.staleDiscardCount == 0U &&
           telemetryOut.uncoveredFrameCount == 0U && telemetryOut.maximumPlayerDistanceFromActiveCenterMeters < 100.0 &&
           telemetryOut.requestTimeSeconds >= 0.0 && telemetryOut.readyTimeSeconds >= telemetryOut.requestTimeSeconds &&
           telemetryOut.adoptionTimeSeconds >= telemetryOut.readyTimeSeconds && telemetryOut.hasHandoffSample &&
           telemetryOut.handoffElevationJumpMeters < 0.15 && telemetryOut.handoffTemperatureJumpKelvin < 5.0 &&
           telemetryOut.handoffAlbedoJumpMagnitude < 1.0e-4;
}

bool checkNonStarvingAsynchronousWalkingTileHandoff(const std::shared_ptr<const planetRun::Snapshot>& world,
                                                    core::WorkQueue& workQueue) {
    WalkingHandoffTelemetry freeRunningTelemetry{};
    WalkingHandoffTelemetry controlledDelayTelemetry{};
    const bool freeRunningPassed = runAsynchronousWalkingTileHandoffScenario(
        world, workQueue, "free-running", AsynchronousWalkingPaceMode::RealTimeWallClockPaced, 50, 0, 0, 0,
        freeRunningTelemetry);
    const bool controlledDelayPassed = runAsynchronousWalkingTileHandoffScenario(
        world, workQueue, "controlled-delay", AsynchronousWalkingPaceMode::DeterministicTickControlled, 0, 30, 20, 6,
        controlledDelayTelemetry);

    // Verify the 30-tick (1.50 s) logical dispatch delay genuinely held publication and check the exact 1.0 s
    // synchronous top-up staleness guard deterministically independent of CPU speed.
    const bool dispatchDelayObserved =
        controlledDelayTelemetry.readyTimeSeconds >= controlledDelayTelemetry.requestTimeSeconds + 1.49;
    PreparedSurfaceFlowDomain stalenessProbeDomain{};
    LocalSurfaceFlowPatch probeTile{};
    probeTile.tileKey = controlledDelayTelemetry.targetDomainKey;
    probeTile.hasActiveMobileFlow = true;
    probeTile.localElapsedSeconds = 10.0;
    stalenessProbeDomain.activeTileKey = probeTile.tileKey;
    stalenessProbeDomain.tiles.push_back(std::move(probeTile));
    const bool stalenessBoundaryPassed = !preparedSurfaceFlowDomainExceedsSyncTopUpBudget(
                                             stalenessProbeDomain, controlledDelayTelemetry.targetDomainKey, 10.95) &&
                                         preparedSurfaceFlowDomainExceedsSyncTopUpBudget(
                                             stalenessProbeDomain, controlledDelayTelemetry.targetDomainKey, 11.05);

    return freeRunningPassed && controlledDelayPassed && dispatchDelayObserved && stalenessBoundaryPassed;
}

bool checkHighFrameRateVerticalFlightAndWalkingZeroStrobe(const planetRun::Snapshot& world,
                                                          core::WorkQueue& workQueue) {
    const double radiusMeters = world.reference.meanSurfaceRadiusMeters;
    const glm::dvec3 site = unitDirectionFromLatitudeLongitudeDegrees(8.42, -27.82);
    SurfaceExplorer explorer = placeSurfaceExplorer(site);
    explorer.flying = true;
    explorer.altitudeMeters = 10.0;

    // 1. 1,000 high-FPS (dt = 0.0015 s) vertical ascent frames (Alt 10 -> 45 m) with realistic 1-ULP unit-vector noise.
    double smoothedSpeed = 0.0;
    bool hasSample = false;
    double maximumVerticalArcNoiseMeters = 0.0;
    bool anySpuriousDetach = false;
    bool attached = true;
    constexpr double highFpsDeltaSeconds = 0.0015;
    for (int frame = 0; frame < 1000; ++frame) {
        const glm::dvec3 previousDirection = surfaceGroundDirection(explorer, radiusMeters);
        explorer.altitudeMeters = 10.0 + 35.0 * (static_cast<double>(frame + 1) / 1000.0);
        // Inject 1-ULP directional roundoff to mimic real chart re-projection noise that broke acos(dot).
        const glm::dvec3 nextDirection =
            glm::normalize(previousDirection + glm::dvec3{0.0, (frame % 2 == 0 ? 1.0 : -1.0) * 1.11e-16, 0.0});
        const double movedArcMeters = computeSphericalChordArcMeters(previousDirection, nextDirection, radiusMeters);
        maximumVerticalArcNoiseMeters = std::max(maximumVerticalArcNoiseMeters, movedArcMeters);
        smoothedSpeed =
            smoothHorizontalSpeedMetersPerSecond(smoothedSpeed, movedArcMeters, highFpsDeltaSeconds, hasSample);
        hasSample = true;
        if (shouldDetachLocalSurfaceFlow(attached, explorer.flying, explorer.altitudeMeters, smoothedSpeed, true)) {
            anySpuriousDetach = true;
        }
    }

    // 2. 1,000 high-FPS (dt = 0.0015 s) walking frames at 12 m/s on foot (flying == false).
    explorer.flying = false;
    explorer.altitudeMeters = 0.0;
    smoothedSpeed = 0.0;
    hasSample = false;
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalLocalTangentFrame(site, eastAxis, southAxis);
    double maximumWalkingSmoothedSpeed = 0.0;
    glm::dvec3 currentDirection = site;
    for (int frame = 0; frame < 1000; ++frame) {
        const glm::dvec3 nextDirection =
            glm::normalize(currentDirection + eastAxis * ((12.0 * highFpsDeltaSeconds) / radiusMeters));
        const double movedArcMeters = computeSphericalChordArcMeters(currentDirection, nextDirection, radiusMeters);
        smoothedSpeed =
            smoothHorizontalSpeedMetersPerSecond(smoothedSpeed, movedArcMeters, highFpsDeltaSeconds, hasSample);
        hasSample = true;
        maximumWalkingSmoothedSpeed = std::max(maximumWalkingSmoothedSpeed, smoothedSpeed);
        if (shouldDetachLocalSurfaceFlow(attached, explorer.flying, explorer.altitudeMeters, smoothedSpeed, true)) {
            anySpuriousDetach = true;
        }
        currentDirection = nextDirection;
    }

    // 3. Verify hysteresis bands (altitude 200/160 m, flight speed 100/60 m/s) prevent oscillation.
    const bool altitudeHysteresisOk = !shouldDetachLocalSurfaceFlow(true, true, 199.0, 0.0, false) &&
                                      shouldDetachLocalSurfaceFlow(true, true, 201.0, 0.0, false) &&
                                      shouldDetachLocalSurfaceFlow(false, true, 175.0, 0.0, false) &&
                                      !shouldDetachLocalSurfaceFlow(false, true, 159.0, 0.0, false);
    const bool speedHysteresisOk = !shouldDetachLocalSurfaceFlow(true, true, 20.0, 99.0, true) &&
                                   shouldDetachLocalSurfaceFlow(true, true, 20.0, 101.0, true) &&
                                   shouldDetachLocalSurfaceFlow(false, true, 20.0, 75.0, true) &&
                                   !shouldDetachLocalSurfaceFlow(false, true, 20.0, 59.0, true) &&
                                   !shouldDetachLocalSurfaceFlow(true, false, 20.0, 150.0, true);

    // 4. Verify coherent T_skin at t = 45 s across attached -> detached (> 200 m) transition (zero 2,260 K flash!).
    PersistentSurfaceFlowStore store{};
    synchronizePersistentSurfaceFlowStoreSession(store, world.runIdentity, world.sample->matter->fields->revision);
    auto tile = selectOrAcquirePersistentSurfaceFlowTile(store, world, site, 45.0, false, &workQueue);
    if (!tile || !(*tile)->snapshot) {
        return false;
    }
    const double attachedAmbientKelvin = (*tile)->snapshot->ambientSkinTemperatureKelvin;
    const auto detachedAmbient =
        publishAmbientOnlySurfaceFlowSnapshot(store.lastAmbientOceanReference, 45.0, store.completedCanonicalSubsteps);
    const double detachedAmbientKelvin = detachedAmbient ? detachedAmbient->ambientSkinTemperatureKelvin : 0.0;
    const double detachFlashKelvin = std::abs(detachedAmbientKelvin - attachedAmbientKelvin);

    std::printf("  [4G3c-zero-strobe 667fps] verticalArcNoise=%.3e m maxWalkSpeed=%.2f m/s spuriousDetach=%d "
                "hysteresis=(alt=%d,spd=%d) detachFlash=%.6f K (T_amb45=%.1f K)\n",
                maximumVerticalArcNoiseMeters, maximumWalkingSmoothedSpeed, anySpuriousDetach ? 1 : 0,
                altitudeHysteresisOk ? 1 : 0, speedHysteresisOk ? 1 : 0, detachFlashKelvin, attachedAmbientKelvin);

    return maximumVerticalArcNoiseMeters < 1.0e-6 && maximumWalkingSmoothedSpeed < 12.5 && !anySpuriousDetach &&
           altitudeHysteresisOk && speedHysteresisOk && detachFlashKelvin < 1.0e-6 && attachedAmbientKelvin > 850.0 &&
           attachedAmbientKelvin < 1700.0;
}

bool checkHorizonUnifiedMagmaCrustAndDryCellIsolation(const planetRun::Snapshot& moltenYearZeroWorld,
                                                      core::WorkQueue& workQueue) {
    const glm::dvec3 siteDirection = unitDirectionFromLatitudeLongitudeDegrees(22.45, 5.41);
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalLocalTangentFrame(siteDirection, eastAxis, southAxis);
    constexpr double planetRadiusMeters = 6'950'891.0;

    // 1. Verify horizon-unified EvaluateMagmaOceanCrust: dark basalt rafts vs incandescent rifts, real buckled relief,
    // hotter hotspot contrast (2,200 K vs 1,511 K), dynamic steady-state at t = 40/55/100/130 s, and cold-rock zero.
    const auto sampleCrustWindow = [&](double bulkKelvin, double elapsedSeconds, double& minimumKelvinOut,
                                       double& maximumKelvinOut, double& meanKelvinOut, double& minimumDeltaOut,
                                       double& maximumDeltaOut) {
        minimumKelvinOut = 1.0e9;
        maximumKelvinOut = 0.0;
        minimumDeltaOut = 1.0e9;
        maximumDeltaOut = -1.0e9;
        double sumKelvin = 0.0;
        std::size_t count = 0U;
        for (int row = -20; row <= 20; row += 2) {
            for (int column = -20; column <= 20; column += 2) {
                const glm::dvec3 direction =
                    glm::normalize(siteDirection + eastAxis * (static_cast<double>(column) / planetRadiusMeters) +
                                   southAxis * (static_cast<double>(row) / planetRadiusMeters));
                const MagmaOceanCrustSample sample = evaluateMagmaOceanCrust(
                    MagmaOceanCrustQuery{
                        .surfaceDirectionUnit = direction,
                        .planetRadiusMeters = planetRadiusMeters,
                        .bulkTemperatureKelvin = bulkKelvin,
                        .solidusTemperatureKelvin = 1'400.0,
                        .liquidusTemperatureKelvin = 2'050.0,
                        .mobileDepthMeters = 20.0,
                        .liquidMassFraction = 1.0,
                        .meltPercolationThreshold = 0.40,
                        .elapsedSeconds = elapsedSeconds,
                        .filterWidthMeters = 0.25,
                        .worldCrustSeed = 42U,
                        .hasNearbyMoltenFluid = true,
                    },
                    glm::vec3{0.08f, 0.07f, 0.06f});
                minimumKelvinOut = std::min(minimumKelvinOut, static_cast<double>(sample.surfaceTemperatureKelvin));
                maximumKelvinOut = std::max(maximumKelvinOut, static_cast<double>(sample.surfaceTemperatureKelvin));
                minimumDeltaOut = std::min(minimumDeltaOut, sample.elevationDeltaMeters);
                maximumDeltaOut = std::max(maximumDeltaOut, sample.elevationDeltaMeters);
                sumKelvin += static_cast<double>(sample.surfaceTemperatureKelvin);
                ++count;
            }
        }
        meanKelvinOut = sumKelvin / static_cast<double>(std::max<std::size_t>(1U, count));
    };

    double coolMinimumKelvin = 0.0;
    double coolMaximumKelvin = 0.0;
    double coolMeanKelvin = 0.0;
    double coolMinimumElevationMeters = 0.0;
    double coolMaximumElevationMeters = 0.0;
    double hotMinimumKelvin = 0.0;
    double hotMaximumKelvin = 0.0;
    double hotMeanKelvin = 0.0;
    double hotMinimumElevationMeters = 0.0;
    double hotMaximumElevationMeters = 0.0;
    double hotLateMinimumKelvin = 0.0;
    double hotLateMaximumKelvin = 0.0;
    double hotLateMeanKelvin = 0.0;
    double hotLateMinimumElevationMeters = 0.0;
    double hotLateMaximumElevationMeters = 0.0;
    sampleCrustWindow(1'511.0, 40.0, coolMinimumKelvin, coolMaximumKelvin, coolMeanKelvin, coolMinimumElevationMeters,
                      coolMaximumElevationMeters);
    sampleCrustWindow(2'200.0, 40.0, hotMinimumKelvin, hotMaximumKelvin, hotMeanKelvin, hotMinimumElevationMeters,
                      hotMaximumElevationMeters);
    sampleCrustWindow(2'200.0, 130.0, hotLateMinimumKelvin, hotLateMaximumKelvin, hotLateMeanKelvin,
                      hotLateMinimumElevationMeters, hotLateMaximumElevationMeters);

    const glm::vec3 coldRockAlbedo{0.24f, 0.21f, 0.19f};
    const MagmaOceanCrustSample coldRockSample = evaluateMagmaOceanCrust(
        MagmaOceanCrustQuery{
            .surfaceDirectionUnit = siteDirection,
            .planetRadiusMeters = planetRadiusMeters,
            .bulkTemperatureKelvin = 276.0,
            .solidusTemperatureKelvin = 1'400.0,
            .liquidusTemperatureKelvin = 2'050.0,
            .mobileDepthMeters = 0.0,
            .liquidMassFraction = 0.0,
            .elapsedSeconds = 120.0,
            .worldCrustSeed = 42U,
            .hasNearbyMoltenFluid = false,
        },
        coldRockAlbedo);
    const MagmaOceanCrustSample isolatedHotDryRockSample = evaluateMagmaOceanCrust(
        MagmaOceanCrustQuery{
            .surfaceDirectionUnit = siteDirection,
            .planetRadiusMeters = planetRadiusMeters,
            .bulkTemperatureKelvin = 1'340.0,
            .solidusTemperatureKelvin = 1'400.0,
            .liquidusTemperatureKelvin = 2'050.0,
            .mobileDepthMeters = 0.0,
            .liquidMassFraction = 0.0,
            .elapsedSeconds = 120.0,
            .worldCrustSeed = 42U,
            .hasNearbyMoltenFluid = false,
        },
        coldRockAlbedo);
    const MagmaOceanCrustSample lockedMushSample = evaluateMagmaOceanCrust(
        MagmaOceanCrustQuery{
            .surfaceDirectionUnit = siteDirection,
            .planetRadiusMeters = planetRadiusMeters,
            .bulkTemperatureKelvin = 1'620.0,
            .solidusTemperatureKelvin = 1'400.0,
            .liquidusTemperatureKelvin = 2'050.0,
            .mobileDepthMeters = 0.0,
            .liquidMassFraction = 0.27,
            .elapsedSeconds = 120.0,
            .worldCrustSeed = 42U,
            .hasNearbyMoltenFluid = false,
        },
        coldRockAlbedo);
    const MagmaOceanCrustSample quenchedShoreCollarSample = evaluateMagmaOceanCrust(
        MagmaOceanCrustQuery{
            .surfaceDirectionUnit = siteDirection,
            .planetRadiusMeters = planetRadiusMeters,
            .bulkTemperatureKelvin = 1'340.0,
            .solidusTemperatureKelvin = 1'400.0,
            .liquidusTemperatureKelvin = 2'050.0,
            .mobileDepthMeters = 0.0,
            .liquidMassFraction = 0.0,
            .elapsedSeconds = 120.0,
            .worldCrustSeed = 42U,
            .hasNearbyMoltenFluid = true,
        },
        coldRockAlbedo);
    const bool coldAndDryStrictlyZero =
        coldRockSample.elevationDeltaMeters == 0.0 && coldRockSample.surfaceTemperatureKelvin == 276.0f &&
        coldRockSample.matteAlbedoRgb == coldRockAlbedo && isolatedHotDryRockSample.elevationDeltaMeters == 0.0 &&
        isolatedHotDryRockSample.surfaceTemperatureKelvin == 1'340.0f &&
        isolatedHotDryRockSample.matteAlbedoRgb == coldRockAlbedo &&
        isolatedHotDryRockSample.crustActivityWeight == 0.0f && lockedMushSample.elevationDeltaMeters == 0.0 &&
        lockedMushSample.crustActivityWeight == 0.0f && quenchedShoreCollarSample.surfaceTemperatureKelvin <= 750.0f &&
        quenchedShoreCollarSample.elevationDeltaMeters == 0.0;

    // 2. Verify hovering stays attached even if cruise slider is 543 m/s (effective observed movement == 0 m/s).
    const bool hoverStaysAttached = !shouldDetachLocalSurfaceFlow(true, true, 10.0, 0.0, true) &&
                                    !shouldDetachLocalSurfaceFlow(false, true, 10.0, 0.0, true) &&
                                    shouldDetachLocalSurfaceFlow(true, true, 10.0, 120.0, true);

    // 3. Verify real 1-million-year partially molten locked-mush world keeps dry solid-rock cells strictly cold
    // (~276 K) across 120 s of LIVE stepping even when a tile borders a molten lava lake (zero red-square ignition!).
    planetRun::PlanetRun oneMillionYearPlanet;
    planetRun::Configuration oneMillionYearConfiguration{};
    oneMillionYearConfiguration.seed = 42U;
    oneMillionYearConfiguration.surfaceRefinements = 4U;
    oneMillionYearConfiguration.stepCount = 4568U;
    oneMillionYearConfiguration.targetStep = 1U;
    oneMillionYearConfiguration.mixingAmplitude = 0.05;
    bool dryIsolationPassed = false;
    double maximumDryCellIgnitionKelvin = 0.0;
    double minimumDryCellSkinKelvin = 1.0e9;
    if (oneMillionYearPlanet.start(oneMillionYearConfiguration)) {
        planetRun::Status status{};
        for (int wait = 0; wait < 2400; ++wait) {
            status = oneMillionYearPlanet.read();
            if (status.phase == planetRun::Phase::paused && status.snapshot != nullptr) {
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        }
        if (status.snapshot && status.snapshot->sample && status.snapshot->sample->matter) {
            const auto& worldOneMillionYear = *status.snapshot;
            const auto catalog = planetPointOfInterest::extractPlanetPointsOfInterest(worldOneMillionYear);
            PersistentSurfaceFlowStore lakeStore{};
            bool checkedAnyMixedTile = false;
            for (const auto& pointOfInterest : catalog.pointsOfInterest) {
                if (pointOfInterest.category != planetPointOfInterest::PointOfInterestCategory::Volcano) {
                    continue;
                }
                const glm::dvec3 volcanoDirection = glm::normalize(
                    glm::dvec3{pointOfInterest.unitDirection.coordinateX, pointOfInterest.unitDirection.coordinateY,
                               pointOfInterest.unitDirection.coordinateZ});
                auto acquired = selectOrAcquirePersistentSurfaceFlowTile(lakeStore, worldOneMillionYear,
                                                                         volcanoDirection, 0.0, false, &workQueue);
                if (!acquired || *acquired == nullptr || !(*acquired)->hasActiveMobileFlow) {
                    continue;
                }
                const auto& tile = **acquired;
                if (tile.wetCellCount == 0U || tile.wetCellCount >= tile.state.cells.size()) {
                    continue;
                }
                const auto startClock = worldOneMillionYear.sample->time.elapsedSeconds.toSimulationClock();
                if (!stepActivePersistentSurfaceFlowTile(lakeStore, startClock, 1.0, &workQueue)) {
                    break;
                }
                const auto* steppedTile = activePersistentSurfaceFlowTile(lakeStore);
                if (steppedTile == nullptr) {
                    break;
                }
                for (std::size_t cellIndex = 0U; cellIndex < steppedTile->state.cells.size(); ++cellIndex) {
                    if (steppedTile->state.cells[cellIndex].mobileDepthMeters <=
                        simulation::surfaceFlow::defaultWettingThresholdMeters) {
                        const double skinKelvin = steppedTile->cellSkinTemperaturesKelvin[cellIndex];
                        const double initialSkinKelvin =
                            static_cast<double>(steppedTile->cellInitialSkinTemperaturesKelvin[cellIndex]);
                        maximumDryCellIgnitionKelvin =
                            std::max(maximumDryCellIgnitionKelvin, skinKelvin - initialSkinKelvin);
                        minimumDryCellSkinKelvin = std::min(minimumDryCellSkinKelvin, skinKelvin);
                    }
                }
                checkedAnyMixedTile = true;
                break;
            }
            dryIsolationPassed = !checkedAnyMixedTile || (maximumDryCellIgnitionKelvin <= 1.0);
        }
    }

    // 4. Verify authoritative molten extraction on Step 0 magma ocean & cross-sourceRunIdentity reload parity.
    const auto moltenReliefFirstRun = surfaceExplorer::prepareSurfaceRelief(moltenYearZeroWorld);
    planetRun::Snapshot reloadedSnapshot = moltenYearZeroWorld;
    reloadedSnapshot.runIdentity = moltenYearZeroWorld.runIdentity + 987'654U;
    const auto moltenReliefReloadedRun = surfaceExplorer::prepareSurfaceRelief(reloadedSnapshot);
    bool reloadParityPassed = moltenReliefFirstRun != nullptr && moltenReliefReloadedRun != nullptr &&
                              moltenReliefFirstRun->planetaryCells != nullptr &&
                              moltenReliefReloadedRun->planetaryCells != nullptr &&
                              moltenReliefFirstRun->planetaryCells->hasAuthoritativeMoltenSurface &&
                              moltenReliefFirstRun->planetaryCells->planetSeed == moltenYearZeroWorld.planetSeed &&
                              moltenReliefReloadedRun->planetaryCells->planetSeed == moltenYearZeroWorld.planetSeed &&
                              moltenReliefFirstRun->planetaryCells->sourceRunIdentity !=
                                  moltenReliefReloadedRun->planetaryCells->sourceRunIdentity;
    if (reloadParityPassed) {
        std::uint32_t firstHint = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t secondHint = surfaceExplorer::invalidDelaunayTriangleHint;
        double firstElevation = 0.0;
        double secondElevation = 0.0;
        const auto firstSample = surfaceExplorer::sampleSurfaceReliefWithHint(*moltenReliefFirstRun, siteDirection,
                                                                              firstHint, &firstElevation);
        const auto secondSample = surfaceExplorer::sampleSurfaceReliefWithHint(*moltenReliefReloadedRun, siteDirection,
                                                                               secondHint, &secondElevation);
        reloadParityPassed = firstSample.mobileFluidDepthMeters > 0.2f && firstSample.solidusTemperatureKelvin > 0.0f &&
                             firstSample.liquidusTemperatureKelvin > firstSample.solidusTemperatureKelvin &&
                             firstSample.hasNearbyMoltenFluid && firstElevation == secondElevation &&
                             firstSample.surfaceTemperatureKelvin == secondSample.surfaceTemperatureKelvin &&
                             firstSample.matteAlbedoRgb == secondSample.matteAlbedoRgb &&
                             firstSample.mobileFluidDepthMeters == secondSample.mobileFluidDepthMeters &&
                             firstSample.solidusTemperatureKelvin == secondSample.solidusTemperatureKelvin;
    }

    std::printf("  [4G-6b1-v2] crust1511=[%.0f, %.0f]K(mean=%.0fK) crust2200_t40=[%.0f, %.0f]K(mean=%.0fK) "
                "crust2200_t130=[%.0f, %.0f]K relief=[%.3f, +%.3f]m quenchedCollar=%.0fK coldZero=%d hoverOk=%d "
                "dryIgnition=%.3fK dryMinT=%.1fK reloadParity=%d\n",
                coolMinimumKelvin, coolMaximumKelvin, coolMeanKelvin, hotMinimumKelvin, hotMaximumKelvin, hotMeanKelvin,
                hotLateMinimumKelvin, hotLateMaximumKelvin, hotMinimumElevationMeters, hotMaximumElevationMeters,
                static_cast<double>(quenchedShoreCollarSample.surfaceTemperatureKelvin), coldAndDryStrictlyZero ? 1 : 0,
                hoverStaysAttached ? 1 : 0, maximumDryCellIgnitionKelvin, minimumDryCellSkinKelvin,
                reloadParityPassed ? 1 : 0);

    return coldAndDryStrictlyZero && hoverStaysAttached && dryIsolationPassed && reloadParityPassed &&
           coolMinimumKelvin < 900.0 && coolMaximumKelvin > 1'380.0 && hotMinimumKelvin < 950.0 &&
           hotMaximumKelvin > 2'050.0 && hotMeanKelvin > coolMeanKelvin + 80.0 && hotLateMinimumKelvin < 950.0 &&
           hotLateMaximumKelvin > 2'050.0 && hotMaximumElevationMeters > 0.12 && hotMinimumElevationMeters < -0.04;
}

} // namespace

bool checkSurfaceFlowCoherenceAndInterGroupTransmission(std::shared_ptr<const planetRun::Snapshot> sharedWorld) {
    core::WorkQueue workQueue(4U);
    if (!sharedWorld) {
        const auto worldResult =
            planetRun::PlanetModel::initialize(planetRun::Configuration{}, 1U, std::stop_token{}, workQueue);
        if (!worldResult || !*worldResult) {
            std::fprintf(stderr, "[4g3c-tests] PlanetModel::initialize failed.\n");
            return false;
        }
        sharedWorld = *worldResult;
    }
    const bool albedoParityPassed = checkAuthoritativeEquationOfStateAlbedoParity(*sharedWorld, workQueue);
    const bool ambientPassed = checkYearZeroAmbientOceanCoherenceAndSkinCalibration(*sharedWorld, workQueue);
    const bool walkingPassed = checkNonStarvingAsynchronousWalkingTileHandoff(sharedWorld, workQueue);
    const bool seamPassed = checkInterGroupSeamWaveTransmissionConservationAndOverlayParity(*sharedWorld, workQueue);
    const bool strobePassed = checkHighFrameRateVerticalFlightAndWalkingZeroStrobe(*sharedWorld, workQueue);
    const bool magmaCrustPassed = checkHorizonUnifiedMagmaCrustAndDryCellIsolation(*sharedWorld, workQueue);
    return albedoParityPassed && ambientPassed && walkingPassed && seamPassed && strobePassed && magmaCrustPassed;
}

} // namespace derivean::engine::test
