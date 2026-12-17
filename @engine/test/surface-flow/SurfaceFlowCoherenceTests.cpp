// Cohesive local surface-flow coherence verification suite (~1,945 lines): covers wave/thermal horizon blending,
// persistent multi-tile walking handoffs (real-time wall-clock and deterministic tick-controlled pacing), and
// high-frame-rate flight/walking attachment stability.
#include "surface-flow/LocalSurfaceFlowPatchTests.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowThermalSkin.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowAttachmentPolicy.hpp"
#include "surface-flow-patch/fn/EvaluateProactiveSurfaceFlowPrefetch.hpp"
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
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

    double previousAmbientKelvin = 1.0e9;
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
        if (!(ambientKelvin > 0.0) || !(ambientKelvin < previousAmbientKelvin)) {
            strictlyMonotonic = false;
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
    const float evaluatedHorizon =
        ambientOnlySnapshot ? evaluateAmbientQuiescentSkinTemperatureKelvin(*ambientOnlySnapshot, 2042.0f) : 2042.0f;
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

    return strictlyMonotonic && (maximumInteriorAmbientGapKelvin <= 120.0) && (waveMaxAmbientGapKelvin <= 120.0) &&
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
                worker.requestCatchUp(world, completed->tileKey, std::move(bundle), store.sessionElapsedSeconds, false);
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
                        worker.requestCatchUp(world, targetKey, std::move(bundle), store.sessionElapsedSeconds, false);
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
           altitudeHysteresisOk && speedHysteresisOk && detachFlashKelvin < 1.0e-6 && attachedAmbientKelvin > 1300.0 &&
           attachedAmbientKelvin < 1700.0;
}

bool checkMagmaOceanConvectiveCrustAndRiftsContract(const planetRun::Snapshot& world, core::WorkQueue& workQueue) {
    const double radiusMeters = world.reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteDirection = unitDirectionFromLatitudeLongitudeDegrees(24.84, -114.22);

    // 1. Evolve 100%-melt magma ocean at 24.84N 114.22W to t = 45 s and measure convective basaltic rafts vs rifts.
    PersistentSurfaceFlowStore primaryStore{};
    auto acquiredTile =
        selectOrAcquirePersistentSurfaceFlowTile(primaryStore, world, siteDirection, 0.0, false, &workQueue);
    if (!acquiredTile || !(*acquiredTile)->hasActiveMobileFlow) {
        return false;
    }
    const WorldSurfaceFlowTileKey siteTileKey = (*acquiredTile)->tileKey;
    const auto initialClock = world.sample->time.elapsedSeconds.toSimulationClock();
    constexpr int totalSubsteps = 900; // 45.0 s at 0.05 s canonical substep
    double maximumVolumeConservationError = 0.0;
    const std::size_t cellCount = (*acquiredTile)->state.cells.size();
    std::vector<double> peakObservedCrustMeters(cellCount, 0.0);
    std::vector<bool> observedFounderingEvent(cellCount, false);
    for (int step = 0; step < totalSubsteps; ++step) {
        const auto stepClock =
            simulation::time::advanceSimulationClock(initialClock, primaryStore.sessionElapsedSeconds);
        auto stepped = stepActivePersistentSurfaceFlowTile(primaryStore, stepClock, 0.05, &workQueue);
        if (!stepped) {
            return false;
        }
        maximumVolumeConservationError =
            std::max(maximumVolumeConservationError, stepped->relativeVolumeConservationError);
        if (step % 10 == 9) {
            if (const auto* activeTile = activePersistentSurfaceFlowTile(primaryStore);
                activeTile != nullptr && activeTile->cellCrustThicknessMeters.size() == cellCount) {
                for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    const double crustMeters = activeTile->cellCrustThicknessMeters[cellIndex];
                    if (peakObservedCrustMeters[cellIndex] >= 0.28 && crustMeters <= 0.08) {
                        observedFounderingEvent[cellIndex] = true;
                    }
                    peakObservedCrustMeters[cellIndex] = std::max(peakObservedCrustMeters[cellIndex], crustMeters);
                }
            }
        }
    }
    std::size_t founderedPlateCellCount = 0U;
    for (const bool didFounder : observedFounderingEvent) {
        if (didFounder) {
            ++founderedPlateCellCount;
        }
    }

    const auto* evolvedTile = activePersistentSurfaceFlowTile(primaryStore);
    if (evolvedTile == nullptr || !evolvedTile->snapshot) {
        return false;
    }

    const auto computeSkinStatistics = [](const LocalSurfaceFlowPatch& patch, double& minimumKelvinOut,
                                          double& maximumKelvinOut, double& meanKelvinOut,
                                          double& standardDeviationKelvinOut, double& minimumCrustMetersOut,
                                          double& maximumCrustMetersOut) {
        minimumKelvinOut = 1.0e9;
        maximumKelvinOut = -1.0e9;
        minimumCrustMetersOut = 1.0e9;
        maximumCrustMetersOut = -1.0e9;
        double sumKelvin = 0.0;
        std::size_t wetCount = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < patch.state.cells.size(); ++cellIndex) {
            if (!(patch.state.cells[cellIndex].mobileDepthMeters > 0.1)) {
                continue;
            }
            const double skinTemperature = patch.cellSkinTemperaturesKelvin[cellIndex];
            const double crustThickness = patch.cellCrustThicknessMeters[cellIndex];
            minimumKelvinOut = std::min(minimumKelvinOut, skinTemperature);
            maximumKelvinOut = std::max(maximumKelvinOut, skinTemperature);
            minimumCrustMetersOut = std::min(minimumCrustMetersOut, crustThickness);
            maximumCrustMetersOut = std::max(maximumCrustMetersOut, crustThickness);
            sumKelvin += skinTemperature;
            ++wetCount;
        }
        meanKelvinOut = wetCount > 0U ? (sumKelvin / static_cast<double>(wetCount)) : 0.0;
        double squaredDeviationSum = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < patch.state.cells.size(); ++cellIndex) {
            if (!(patch.state.cells[cellIndex].mobileDepthMeters > 0.1)) {
                continue;
            }
            const double difference = patch.cellSkinTemperaturesKelvin[cellIndex] - meanKelvinOut;
            squaredDeviationSum += difference * difference;
        }
        standardDeviationKelvinOut =
            wetCount > 0U ? std::sqrt(squaredDeviationSum / static_cast<double>(wetCount)) : 0.0;
    };

    double minimumSkinKelvin = 0.0;
    double maximumSkinKelvin = 0.0;
    double meanSkinKelvin = 0.0;
    double standardDeviationKelvin = 0.0;
    double minimumCrustMeters = 0.0;
    double maximumCrustMeters = 0.0;
    computeSkinStatistics(*evolvedTile, minimumSkinKelvin, maximumSkinKelvin, meanSkinKelvin, standardDeviationKelvin,
                          minimumCrustMeters, maximumCrustMeters);
    const double temperatureRangeKelvin = maximumSkinKelvin - minimumSkinKelvin;

    // 2. Verify A -> B (400 m east) -> A camera independence is bit-exact at t = 15 s.
    PersistentSurfaceFlowStore baselineFifteenStore{};
    PersistentSurfaceFlowStore detourStore{};
    const glm::dvec3 detourDirection =
        glm::normalize(siteDirection + evolvedTile->eastAxisUnit * (400.0 / radiusMeters));
    if (!selectOrAcquirePersistentSurfaceFlowTile(baselineFifteenStore, world, siteDirection, 0.0, false, &workQueue) ||
        !selectOrAcquirePersistentSurfaceFlowTile(detourStore, world, siteDirection, 0.0, false, &workQueue)) {
        return false;
    }
    for (int step = 0; step < 300; ++step) {
        const auto stepClock =
            simulation::time::advanceSimulationClock(initialClock, baselineFifteenStore.sessionElapsedSeconds);
        if (!stepActivePersistentSurfaceFlowTile(baselineFifteenStore, stepClock, 0.05, &workQueue)) {
            return false;
        }
    }
    for (int step = 0; step < 100; ++step) {
        const auto stepClock =
            simulation::time::advanceSimulationClock(initialClock, detourStore.sessionElapsedSeconds);
        if (!stepActivePersistentSurfaceFlowTile(detourStore, stepClock, 0.05, &workQueue)) {
            return false;
        }
    }
    if (!selectOrAcquirePersistentSurfaceFlowTile(detourStore, world, detourDirection,
                                                  detourStore.sessionElapsedSeconds, false, &workQueue)) {
        return false;
    }
    for (int step = 0; step < 100; ++step) {
        const auto stepClock =
            simulation::time::advanceSimulationClock(initialClock, detourStore.sessionElapsedSeconds);
        if (!stepActivePersistentSurfaceFlowTile(detourStore, stepClock, 0.05, &workQueue)) {
            return false;
        }
    }
    if (!selectOrAcquirePersistentSurfaceFlowTile(detourStore, world, siteDirection, detourStore.sessionElapsedSeconds,
                                                  false, &workQueue)) {
        return false;
    }
    for (int step = 0; step < 100; ++step) {
        const auto stepClock =
            simulation::time::advanceSimulationClock(initialClock, detourStore.sessionElapsedSeconds);
        if (!stepActivePersistentSurfaceFlowTile(detourStore, stepClock, 0.05, &workQueue)) {
            return false;
        }
    }
    const auto* baselineFifteenTile = activePersistentSurfaceFlowTile(baselineFifteenStore);
    const auto* returnedTile = activePersistentSurfaceFlowTile(detourStore);
    if (baselineFifteenTile == nullptr || returnedTile == nullptr || returnedTile->tileKey != siteTileKey) {
        return false;
    }
    bool cameraIndependenceBitwiseExact = true;
    double maximumCameraTemperatureDifferenceKelvin = 0.0;
    double maximumCameraDepthDifferenceMeters = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < baselineFifteenTile->state.cells.size(); ++cellIndex) {
        maximumCameraDepthDifferenceMeters = std::max(
            maximumCameraDepthDifferenceMeters, std::abs(baselineFifteenTile->state.cells[cellIndex].mobileDepthMeters -
                                                         returnedTile->state.cells[cellIndex].mobileDepthMeters));
        maximumCameraTemperatureDifferenceKelvin =
            std::max(maximumCameraTemperatureDifferenceKelvin,
                     std::abs(baselineFifteenTile->cellSkinTemperaturesKelvin[cellIndex] -
                              returnedTile->cellSkinTemperaturesKelvin[cellIndex]));
        if (baselineFifteenTile->state.cells[cellIndex].mobileDepthMeters !=
                returnedTile->state.cells[cellIndex].mobileDepthMeters ||
            baselineFifteenTile->cellSkinTemperaturesKelvin[cellIndex] !=
                returnedTile->cellSkinTemperaturesKelvin[cellIndex] ||
            baselineFifteenTile->cellCrustThicknessMeters[cellIndex] !=
                returnedTile->cellCrustThicknessMeters[cellIndex]) {
            cameraIndependenceBitwiseExact = false;
        }
    }

    // 3. Verify 1T == 6T bit-exact thread determinism over 10 s of convective crust growth.
    core::WorkQueue singleThreadQueue(1U);
    core::WorkQueue sixThreadQueue(6U);
    PersistentSurfaceFlowStore singleThreadStore{};
    PersistentSurfaceFlowStore sixThreadStore{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(singleThreadStore, world, siteDirection, 0.0, false,
                                                  &singleThreadQueue) ||
        !selectOrAcquirePersistentSurfaceFlowTile(sixThreadStore, world, siteDirection, 0.0, false, &sixThreadQueue)) {
        return false;
    }
    for (int step = 0; step < 200; ++step) {
        const auto stepClock =
            simulation::time::advanceSimulationClock(initialClock, singleThreadStore.sessionElapsedSeconds);
        if (!stepActivePersistentSurfaceFlowTile(singleThreadStore, stepClock, 0.05, &singleThreadQueue) ||
            !stepActivePersistentSurfaceFlowTile(sixThreadStore, stepClock, 0.05, &sixThreadQueue)) {
            return false;
        }
    }
    const auto* singleThreadTile = activePersistentSurfaceFlowTile(singleThreadStore);
    const auto* sixThreadTile = activePersistentSurfaceFlowTile(sixThreadStore);
    bool threadParityBitwiseExact = singleThreadTile != nullptr && sixThreadTile != nullptr;
    if (threadParityBitwiseExact) {
        for (std::size_t cellIndex = 0U; cellIndex < singleThreadTile->state.cells.size(); ++cellIndex) {
            if (singleThreadTile->cellSkinTemperaturesKelvin[cellIndex] !=
                    sixThreadTile->cellSkinTemperaturesKelvin[cellIndex] ||
                singleThreadTile->cellCrustThicknessMeters[cellIndex] !=
                    sixThreadTile->cellCrustThicknessMeters[cellIndex] ||
                singleThreadTile->state.cells[cellIndex].mobileDepthMeters !=
                    sixThreadTile->state.cells[cellIndex].mobileDepthMeters) {
                threadParityBitwiseExact = false;
                break;
            }
        }
    }

    // 4. Verify First-Law two-layer thermal energy conservation (< 1e-12) and quiescent zero-forcing flatness (RMS ==
    // 0).
    LocalSurfaceFlowPatch closedConvectivePatch{};
    initializeLocalSurfaceFlowPatch(closedConvectivePatch, world, siteDirection, initialClock, nullptr, 1U, false,
                                    false);
    if (!closedConvectivePatch.hasActiveMobileFlow) {
        return false;
    }
    for (auto& cell : closedConvectivePatch.state.cells) {
        cell.boundaryRelaxationRatePerSecond = 0.0;
    }
    std::ranges::fill(closedConvectivePatch.cellOpenBoundaryMask, static_cast<std::uint8_t>(0U));
    std::ranges::fill(closedConvectivePatch.cellBoundaryOpenFaceLengthsMeters, 0.0);
    closedConvectivePatch.solverConfiguration.enableThermalEvolution = true;
    closedConvectivePatch.solverConfiguration.enablePhaseExchange = false;
    const double initialTwoLayerEnergyJoules = computePatchTotalTwoLayerThermalEnergyJoules(closedConvectivePatch);
    auto closedLedger =
        stepLocalSurfaceFlowPatch(closedConvectivePatch, initialClock, 10.0, nullptr, &workQueue, nullptr, 0U, false);
    if (!closedLedger) {
        return false;
    }
    const double finalTwoLayerEnergyJoules = computePatchTotalTwoLayerThermalEnergyJoules(closedConvectivePatch);
    const double expectedEnergyDeltaJoules =
        closedLedger->absorbedSolarEnergyJoules + closedLedger->substrateConductionEnergyJoules +
        closedLedger->viscousDissipationEnergyJoules - closedLedger->radiatedEnergyJoules;
    const double actualEnergyDeltaJoules = finalTwoLayerEnergyJoules - initialTwoLayerEnergyJoules;
    const double relativeEnergyConservationError = std::abs(actualEnergyDeltaJoules - expectedEnergyDeltaJoules) /
                                                   std::max(1.0, std::abs(initialTwoLayerEnergyJoules));

    LocalSurfaceFlowPatch quiescentTankPatch{};
    initializeLocalSurfaceFlowPatch(quiescentTankPatch, world, siteDirection, initialClock, nullptr, 1U, false, false);
    quiescentTankPatch.enableAstronomicalForcing = false;
    std::ranges::fill(quiescentTankPatch.cellOpenBoundaryMask, static_cast<std::uint8_t>(0U));
    std::ranges::fill(quiescentTankPatch.cellBoundaryOpenFaceLengthsMeters, 0.0);
    std::ranges::fill(quiescentTankPatch.state.edgeUnitDischargesSquareMetersPerSecond, 0.0);
    const auto templateCell = quiescentTankPatch.state.cells.front();
    for (std::size_t cellIndex = 0U; cellIndex < quiescentTankPatch.state.cells.size(); ++cellIndex) {
        auto& cell = quiescentTankPatch.state.cells[cellIndex];
        cell = templateCell;
        cell.boundaryRelaxationRatePerSecond = 0.0;
        cell.bedElevationMeters = 0.0;
        cell.mobileDepthMeters = 4.0;
        cell.accretedBedThicknessMeters = 0.0;
        quiescentTankPatch.cellBaseElevationsMeters[cellIndex] = 4.0;
        quiescentTankPatch.cellInitialBedsMeters[cellIndex] = 0.0;
        quiescentTankPatch.cellSkinTemperaturesKelvin[cellIndex] = templateCell.temperatureKelvin;
        quiescentTankPatch.cellCrustThicknessMeters[cellIndex] = defaultRadiativeConductiveBoundaryLayerMeters;
    }
    if (!stepLocalSurfaceFlowPatch(quiescentTankPatch, initialClock, 15.0, nullptr, &workQueue, nullptr, 0U, false)) {
        return false;
    }
    double quiescentElevationSquaredSum = 0.0;
    double quiescentMinimumSkinKelvin = 1.0e9;
    double quiescentMaximumSkinKelvin = -1.0e9;
    for (std::size_t cellIndex = 0U; cellIndex < quiescentTankPatch.state.cells.size(); ++cellIndex) {
        const double elevationError = (quiescentTankPatch.state.cells[cellIndex].bedElevationMeters +
                                       quiescentTankPatch.state.cells[cellIndex].mobileDepthMeters) -
                                      4.0;
        quiescentElevationSquaredSum += elevationError * elevationError;
        quiescentMinimumSkinKelvin =
            std::min(quiescentMinimumSkinKelvin, quiescentTankPatch.cellSkinTemperaturesKelvin[cellIndex]);
        quiescentMaximumSkinKelvin =
            std::max(quiescentMaximumSkinKelvin, quiescentTankPatch.cellSkinTemperaturesKelvin[cellIndex]);
    }
    const double quiescentElevationRootMeanSquareMeters =
        std::sqrt(quiescentElevationSquaredSum / static_cast<double>(quiescentTankPatch.state.cells.size()));
    const double quiescentSkinSpreadKelvin = quiescentMaximumSkinKelvin - quiescentMinimumSkinKelvin;

    // 5. Verify seamless 128 m interior tile border continuity inside the coupled domain.
    const WorldSurfaceFlowTileKey eastNeighborKey =
        resolveCardinalNeighborTileKey(siteTileKey, TileBorderSide::East, radiusMeters);
    double maximumBorderOverlayDifferenceMeters = 0.0;
    if (const auto neighborIterator = primaryStore.tiles.find(eastNeighborKey);
        neighborIterator != primaryStore.tiles.end() && neighborIterator->second.patch.hasActiveMobileFlow) {
        auto& eastNeighborTile = primaryStore.tiles.at(eastNeighborKey).patch;
        const auto neighborSnapshot =
            publishPersistentSurfaceFlowNeighborhoodSnapshot(primaryStore, eastNeighborTile, 0U, &workQueue);
        if (neighborSnapshot) {
            for (int southStep = -48; southStep <= 48; southStep += 16) {
                const glm::dvec3 seamPoint = glm::normalize(
                    evolvedTile->centerDirectionUnit + evolvedTile->eastAxisUnit * (64.0 / radiusMeters) +
                    evolvedTile->southAxisUnit * (static_cast<double>(southStep) / radiusMeters));
                double firstElevation = 0.0;
                float firstTemperature = 0.0f;
                glm::vec3 firstAlbedo{0.0f};
                double secondElevation = 0.0;
                float secondTemperature = 0.0f;
                glm::vec3 secondAlbedo{0.0f};
                if (sampleLocalSurfaceFlowOverlay(*evolvedTile->snapshot, seamPoint, 0.0, 0.0f, glm::vec3{0.0f},
                                                  firstElevation, firstTemperature, firstAlbedo) &&
                    sampleLocalSurfaceFlowOverlay(*neighborSnapshot, seamPoint, 0.0, 0.0f, glm::vec3{0.0f},
                                                  secondElevation, secondTemperature, secondAlbedo)) {
                    maximumBorderOverlayDifferenceMeters =
                        std::max(maximumBorderOverlayDifferenceMeters, std::abs(firstElevation - secondElevation));
                }
            }
        }
    }

    std::printf(
        "  [4G6b1-convective-crust 24.84N t=45s] skin=[%.1f, %.1f] K (range=%.1f K std=%.1f K mean=%.1f K) "
        "crust=[%.3f, %.3f] m founderedCells=%zu | volErr=%.2e energyErr=%.2e | A->B->A=(%.6f m, %.6f K, bit=%d) | "
        "1T==6T=%d | quiescent=(RMS=%.3e m spread=%.2e K) seamDiff=%.6f m\n",
        minimumSkinKelvin, maximumSkinKelvin, temperatureRangeKelvin, standardDeviationKelvin, meanSkinKelvin,
        minimumCrustMeters, maximumCrustMeters, founderedPlateCellCount, maximumVolumeConservationError,
        relativeEnergyConservationError, maximumCameraDepthDifferenceMeters, maximumCameraTemperatureDifferenceKelvin,
        cameraIndependenceBitwiseExact ? 1 : 0, threadParityBitwiseExact ? 1 : 0,
        quiescentElevationRootMeanSquareMeters, quiescentSkinSpreadKelvin, maximumBorderOverlayDifferenceMeters);

    return standardDeviationKelvin >= 120.0 && temperatureRangeKelvin >= 450.0 && maximumCrustMeters > 0.25 &&
           minimumCrustMeters < 0.05 && founderedPlateCellCount > 0U && maximumVolumeConservationError < 1.0e-12 &&
           relativeEnergyConservationError < 1.0e-12 && cameraIndependenceBitwiseExact && threadParityBitwiseExact &&
           quiescentElevationRootMeanSquareMeters == 0.0 && quiescentSkinSpreadKelvin < 1.0e-9 &&
           maximumBorderOverlayDifferenceMeters < 1.0e-3;
}

bool checkLocalizedLavaLakeWalkingZeroStrobeAndZeroSquareSeam(const planetRun::Snapshot& baseWorld,
                                                              core::WorkQueue& workQueue) {
    if (!baseWorld.sample || !baseWorld.sample->matter || !baseWorld.sample->matter->grid ||
        !baseWorld.sample->matter->fields || !baseWorld.crustalSurface) {
        return false;
    }

    // Construct an authoritative localized molten lake on a 280 K solid crust planet by keeping a single Voronoi
    // column molten while cooling every other surface column to 280 K solid rock via the exact EOS.
    auto lakeWorld = std::make_shared<planetRun::Snapshot>(baseWorld);
    auto customCrustal = std::make_shared<simulation::crustalSurface::CrustalSurfaceState>(*baseWorld.crustalSurface);
    const auto& matter = *baseWorld.sample->matter;
    const auto& grid = *matter.grid;
    const auto& fields = *matter.fields;
    const auto laws = simulation::thermodynamics::defaultComponentLaws();
    const std::uint32_t hotColumnIndex = 0U;
    const auto toUnitDvec3 = [](core::Vector3Double vector) noexcept {
        return glm::normalize(glm::dvec3{vector.coordinateX, vector.coordinateY, vector.coordinateZ});
    };
    const glm::dvec3 hotCenterDirection = toUnitDvec3(grid.cellDirections[hotColumnIndex]);
    std::uint32_t coldNeighborColumnIndex = 1U;
    double bestNeighborDot = -2.0;
    for (std::uint32_t columnIndex = 1U; columnIndex < grid.totalCellCount; ++columnIndex) {
        const double directionDot = glm::dot(hotCenterDirection, toUnitDvec3(grid.cellDirections[columnIndex]));
        if (directionDot > bestNeighborDot) {
            bestNeighborDot = directionDot;
            coldNeighborColumnIndex = columnIndex;
        }
    }

    planetRun::MaterialColumn::States customMaterialStates;
    customMaterialStates.reserve(baseWorld.material.size());
    for (std::size_t stateIndex = 0U; stateIndex < baseWorld.material.size(); ++stateIndex) {
        customMaterialStates.push_back(baseWorld.material[stateIndex]);
    }
    auto customSkinTemperatures = std::make_shared<std::vector<double>>(grid.totalCellCount, 280.0);
    (*customSkinTemperatures)[hotColumnIndex] = baseWorld.surfaceSkinTemperatureKelvin(hotColumnIndex);
    for (std::uint32_t columnIndex = 0U; columnIndex < grid.totalCellCount; ++columnIndex) {
        if (columnIndex == hotColumnIndex) {
            continue;
        }
        const std::uint32_t topCellIndex = world::surfaceCellIndex(columnIndex, fields.radialLayerCount);
        if (topCellIndex < customMaterialStates.size() && topCellIndex + 1U < fields.componentOffsets.size()) {
            const std::size_t beginSlot = fields.componentOffsets[topCellIndex];
            const std::size_t endSlot = fields.componentOffsets[topCellIndex + 1U];
            const std::span<const world::ComponentMass> components(fields.components.data() + beginSlot,
                                                                   endSlot - beginSlot);
            const double pressurePascals = std::max(0.0, customMaterialStates[topCellIndex].pressurePascals);
            if (auto coldState = simulation::thermodynamics::evaluateAtPressureAndTemperature(components, laws,
                                                                                              pressurePascals, 280.0);
                coldState) {
                customMaterialStates[topCellIndex] = *coldState;
            }
        }
        if (columnIndex < customCrustal->surfaceSkinTemperatureKelvin.size()) {
            customCrustal->surfaceSkinTemperatureKelvin[columnIndex] = 280.0f;
        }
    }
    lakeWorld->material = planetRun::MaterialColumn(baseWorld.sample->matter->fields, std::move(customMaterialStates));
    lakeWorld->crustalSurface = std::move(customCrustal);
    lakeWorld->columnSurfaceSkinTemperaturesKelvin = std::move(customSkinTemperatures);
    const double radiusMeters = lakeWorld->reference.meanSurfaceRadiusMeters;
    const std::uint64_t matterRevision = fields.revision;
    const glm::dvec3 coldCenterDirection = toUnitDvec3(grid.cellDirections[coldNeighborColumnIndex]);

    const auto authoritativeElevation = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(*lakeWorld);
    std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
    std::uint32_t locationHint = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t elevationHint = std::numeric_limits<std::uint32_t>::max();
    const auto isDirectionWet = [&](glm::dvec3 direction) -> bool {
        AuthoritativeFlowColumnData sampled =
            sampleAuthoritativeFlowColumnAtDirection(*lakeWorld, direction, locationHint, columnCache);
        if (!sampled.valid) {
            return false;
        }
        applyAuthoritativeElevationAndCascadeMeltToFlowColumn(authoritativeElevation, direction, elevationHint,
                                                              sampled);
        return evaluateInitialMobileLayerSample(sampled).mobileDepthMeters >
               simulation::surfaceFlow::defaultWettingThresholdMeters;
    };

    const glm::dvec3 radialTangentStart =
        glm::normalize(coldCenterDirection - glm::dot(coldCenterDirection, hotCenterDirection) * hotCenterDirection);
    const glm::dvec3 radialBitangent = glm::normalize(glm::cross(hotCenterDirection, radialTangentStart));
    const auto locateShorelineAtAzimuth = [&](double azimuthRadians, glm::dvec3& shoreDirectionOut,
                                              glm::dvec3& outwardNormalOut) -> bool {
        const glm::dvec3 sweepDirection =
            radialTangentStart * std::cos(azimuthRadians) + radialBitangent * std::sin(azimuthRadians);
        const glm::dvec3 farColdDirection = glm::normalize(hotCenterDirection * 0.25 + sweepDirection * 0.968);
        if (!isDirectionWet(hotCenterDirection) || isDirectionWet(farColdDirection)) {
            return false;
        }
        double wetFraction = 0.0;
        double dryFraction = 1.0;
        for (int iteration = 0; iteration < 44; ++iteration) {
            const double midpoint = 0.5 * (wetFraction + dryFraction);
            const glm::dvec3 probeDirection =
                glm::normalize(hotCenterDirection * (1.0 - midpoint) + farColdDirection * midpoint);
            if (isDirectionWet(probeDirection)) {
                wetFraction = midpoint;
            } else {
                dryFraction = midpoint;
            }
        }
        shoreDirectionOut = glm::normalize(hotCenterDirection * (1.0 - wetFraction) + farColdDirection * wetFraction);
        outwardNormalOut =
            glm::normalize(farColdDirection - glm::dot(farColdDirection, shoreDirectionOut) * shoreDirectionOut);
        return true;
    };

    // Sweep azimuthally around the molten pool tracking the exact shoreline until it crosses a canonical 3 x 3
    // inter-domain boundary so both sides of the 128 m inter-domain seam are partially wet and an adjacent 100% dry
    // rock tile sits immediately outside the shoreline.
    glm::dvec3 seamShoreDirection{};
    glm::dvec3 outwardDryNormal{};
    glm::dvec3 lakeSideProbeA{};
    glm::dvec3 lakeSideProbeB{};
    WorldSurfaceFlowTileKey wetDomainATileKey{};
    WorldSurfaceFlowTileKey wetDomainBTileKey{};
    bool foundInterDomainShoreline = false;

    glm::dvec3 edgeDryShoreDirection{};
    glm::dvec3 edgeDryOutwardNormal{};
    WorldSurfaceFlowTileKey edgeDryTileKey{};
    bool foundEdgeAdjacentDryTile = false;

    auto isTileDryOnExactCellBorder = [&](const WorldSurfaceFlowTileKey& tileKey) -> bool {
        constexpr std::uint32_t side = defaultLocalFlowGridSideCells;
        for (std::uint32_t index = 0U; index < side; ++index) {
            if (isDirectionWet(computeWorldSurfaceFlowTileCellDirection(tileKey, 0U, index, side, radiusMeters)) ||
                isDirectionWet(
                    computeWorldSurfaceFlowTileCellDirection(tileKey, side - 1U, index, side, radiusMeters)) ||
                isDirectionWet(computeWorldSurfaceFlowTileCellDirection(tileKey, index, 0U, side, radiusMeters)) ||
                isDirectionWet(
                    computeWorldSurfaceFlowTileCellDirection(tileKey, index, side - 1U, side, radiusMeters))) {
                return false;
            }
        }
        return !isDirectionWet(computeWorldSurfaceFlowTileCenterDirection(tileKey, radiusMeters));
    };

    glm::dvec3 previousShoreDirection{};
    glm::dvec3 previousOutwardNormal{};
    if (!locateShorelineAtAzimuth(0.0, previousShoreDirection, previousOutwardNormal)) {
        std::fprintf(stderr, "[4G6b1-lava-lake] Failed to locate initial shoreline azimuth.\n");
        return false;
    }
    glm::dvec3 previousWetProbe =
        glm::normalize(previousShoreDirection - previousOutwardNormal * (24.0 / radiusMeters));
    WorldSurfaceFlowTileKey previousWetKey =
        quantizeWorldSurfaceFlowTileKey(lakeWorld->runIdentity, matterRevision, previousWetProbe, radiusMeters);
    for (int azimuthStep = 1; azimuthStep <= 2000 && (!foundInterDomainShoreline || !foundEdgeAdjacentDryTile);
         ++azimuthStep) {
        glm::dvec3 currentShoreDirection{};
        glm::dvec3 currentOutwardNormal{};
        if (!locateShorelineAtAzimuth(static_cast<double>(azimuthStep) * 1.5e-5, currentShoreDirection,
                                      currentOutwardNormal)) {
            continue;
        }
        const glm::dvec3 currentWetProbe =
            glm::normalize(currentShoreDirection - currentOutwardNormal * (24.0 / radiusMeters));
        if (!isDirectionWet(currentWetProbe)) {
            continue;
        }
        const WorldSurfaceFlowTileKey currentWetKey =
            quantizeWorldSurfaceFlowTileKey(lakeWorld->runIdentity, matterRevision, currentWetProbe, radiusMeters);
        if (!foundInterDomainShoreline && currentWetKey != previousWetKey &&
            canonicalDomainIdentityKey(currentWetKey, radiusMeters) !=
                canonicalDomainIdentityKey(previousWetKey, radiusMeters)) {
            seamShoreDirection = currentShoreDirection;
            outwardDryNormal = currentOutwardNormal;
            lakeSideProbeA = previousWetProbe;
            lakeSideProbeB = currentWetProbe;
            wetDomainATileKey = previousWetKey;
            wetDomainBTileKey = currentWetKey;
            foundInterDomainShoreline = true;
        }
        if (!foundEdgeAdjacentDryTile) {
            for (const double probeOffsetMeters : std::array<double, 3U>{20.0, 48.0, 76.0}) {
                const glm::dvec3 candidateDryDirection =
                    glm::normalize(currentShoreDirection + currentOutwardNormal * (probeOffsetMeters / radiusMeters));
                const WorldSurfaceFlowTileKey candidateDryKey = quantizeWorldSurfaceFlowTileKey(
                    lakeWorld->runIdentity, matterRevision, candidateDryDirection, radiusMeters);
                if (candidateDryKey != currentWetKey &&
                    computeSphericalChordArcMeters(
                        computeWorldSurfaceFlowTileCenterDirection(candidateDryKey, radiusMeters),
                        currentShoreDirection, radiusMeters) < 95.0 &&
                    isTileDryOnExactCellBorder(candidateDryKey)) {
                    edgeDryShoreDirection = currentShoreDirection;
                    edgeDryOutwardNormal = currentOutwardNormal;
                    edgeDryTileKey = candidateDryKey;
                    foundEdgeAdjacentDryTile = true;
                    break;
                }
            }
        }
        previousShoreDirection = currentShoreDirection;
        previousOutwardNormal = currentOutwardNormal;
        previousWetProbe = currentWetProbe;
        previousWetKey = currentWetKey;
    }
    if (!foundInterDomainShoreline || !foundEdgeAdjacentDryTile) {
        std::fprintf(stderr, "[4G6b1-lava-lake] Failed to locate inter-domain shoreline (%d) or dry neighbor (%d).\n",
                     foundInterDomainShoreline ? 1 : 0, foundEdgeAdjacentDryTile ? 1 : 0);
        return false;
    }

    const glm::dvec3 drySideProbe = glm::normalize(seamShoreDirection + outwardDryNormal * (16.0 / radiusMeters));

    // 1. Evolve t = 0..15 s while standing on wetDomainATileKey (Domain A). Verify wetDomainBTileKey (Domain B) is
    // jointly owned and cooled across the 128 m inter-domain seam with zero square temperature cliff.
    PersistentSurfaceFlowStore store{};
    auto initialTile =
        selectOrAcquirePersistentSurfaceFlowTile(store, *lakeWorld, lakeSideProbeA, 0.0, false, &workQueue);
    if (!initialTile || !(*initialTile)->hasActiveMobileFlow || !(*initialTile)->snapshot) {
        std::fprintf(stderr, "[4G6b1-lava-lake] Initial lake tile failed to acquire.\n");
        return false;
    }
    const auto initialClock = lakeWorld->sample->time.elapsedSeconds.toSimulationClock();
    for (int step = 0; step < 300; ++step) {
        const auto stepClock = simulation::time::advanceSimulationClock(initialClock, store.sessionElapsedSeconds);
        if (!stepActivePersistentSurfaceFlowTile(store, stepClock, 0.05, &workQueue)) {
            std::fprintf(stderr, "[4G6b1-lava-lake] Step failed at step %d.\n", step);
            return false;
        }
    }
    const auto* evolvedTileA = activePersistentSurfaceFlowTile(store);
    if (evolvedTileA == nullptr || !evolvedTileA->snapshot) {
        std::fprintf(stderr, "[4G6b1-lava-lake] Active tile snapshot missing after step.\n");
        return false;
    }
    const bool neighborDomainBJointlyResident =
        store.tiles.contains(wetDomainBTileKey) && store.tiles.at(wetDomainBTileKey).patch.hasActiveMobileFlow &&
        store.tiles.at(wetDomainBTileKey).patch.completedCanonicalSubsteps == evolvedTileA->completedCanonicalSubsteps;

    double elevationWetA = 0.0;
    float temperatureWetA = 0.0f;
    glm::vec3 albedoWetA{0.0f};
    double elevationWetB = 0.0;
    float temperatureWetB = 0.0f;
    glm::vec3 albedoWetB{0.0f};
    double elevationDry = 0.0;
    float temperatureDry = 0.0f;
    glm::vec3 albedoDry{0.0f};
    if (!sampleLocalSurfaceFlowOverlay(*evolvedTileA->snapshot, lakeSideProbeA, 0.0, 280.0f, glm::vec3{0.2f},
                                       elevationWetA, temperatureWetA, albedoWetA) ||
        !sampleLocalSurfaceFlowOverlay(*evolvedTileA->snapshot, lakeSideProbeB, 0.0, 280.0f, glm::vec3{0.2f},
                                       elevationWetB, temperatureWetB, albedoWetB) ||
        !sampleLocalSurfaceFlowOverlay(*evolvedTileA->snapshot, drySideProbe, 0.0, 280.0f, glm::vec3{0.2f},
                                       elevationDry, temperatureDry, albedoDry)) {
        std::fprintf(stderr, "[4G6b1-lava-lake] Overlay sampling failed for lake/dry probes.\n");
        return false;
    }
    const double crossSeamLakeTemperatureDifferenceKelvin =
        std::abs(static_cast<double>(temperatureWetA) - static_cast<double>(temperatureWetB));

    // 2. Walk back and forth across the shoreline in 0.5 m steps AND across the 128 m tile boundary onto an adjacent
    // 100% dry rock tile. Verify live flow NEVER toggles OFF (zero walking strobe) and lake temperature stays stable.
    bool visitedFullyDryNeighborTile = false;
    bool sampledLakeFromDryNeighborTile = false;
    bool allWalkingStepsRemainedAttached = true;
    double maximumLakeWalkingStrobeKelvin = 0.0;
    double sampledDryNeighborLakeTemperatureKelvin = 0.0;
    double dryNeighborRimDifferenceKelvin = 0.0;
    const auto isSurroundedLakeCell = [](const LocalSurfaceFlowPatch& patch, std::uint32_t row, std::uint32_t column,
                                         double minimumDepthMeters, bool includeAccretedCrust) noexcept {
        const std::uint32_t side = patch.gridSideCells;
        if (row < 1U || row + 1U >= side || column < 1U || column + 1U >= side) {
            return false;
        }
        for (int deltaRow = -1; deltaRow <= 1; ++deltaRow) {
            for (int deltaColumn = -1; deltaColumn <= 1; ++deltaColumn) {
                const std::size_t neighborIndex = static_cast<std::size_t>(static_cast<int>(row) + deltaRow) * side +
                                                  static_cast<std::size_t>(static_cast<int>(column) + deltaColumn);
                if (neighborIndex >= patch.state.cells.size()) {
                    return false;
                }
                const auto& cell = patch.state.cells[neighborIndex];
                const bool hasFluidOrCrust =
                    cell.mobileDepthMeters > minimumDepthMeters ||
                    (includeAccretedCrust && cell.accretedBedThicknessMeters > minimumDepthMeters);
                if (!hasFluidOrCrust) {
                    return false;
                }
            }
        }
        return true;
    };

    // Select a smooth interior wet lake cell inside wetDomainATileKey (entire 3 x 3 stencil wet, away from steep rift
    // walls) inside the 96 m unblended disc of both wetA and wetB so blendWeight == 1.0 during shoreline walking.
    glm::dvec3 trackedProbeDirection = lakeSideProbeA;
    double trackedReferenceKelvin = static_cast<double>(temperatureWetA);
    double bestInteriorContrastKelvin = std::numeric_limits<double>::max();
    const glm::dvec3 wetBCenterDirection = computeWorldSurfaceFlowTileCenterDirection(wetDomainBTileKey, radiusMeters);
    const double unblendedDiscRadiusMeters =
        evolvedTileA->snapshot->halfExtentMeters - evolvedTileA->snapshot->edgeBlendMarginMeters - 2.0;
    if (const auto wetAIterator = store.tiles.find(wetDomainATileKey);
        wetAIterator != store.tiles.end() && wetAIterator->second.patch.hasActiveMobileFlow) {
        const auto& wetPatch = wetAIterator->second.patch;
        const std::uint32_t side = wetPatch.gridSideCells;
        for (std::uint32_t row = 1U; row + 1U < side; ++row) {
            for (std::uint32_t column = 1U; column + 1U < side; ++column) {
                if (!isSurroundedLakeCell(wetPatch, row, column, 0.002, false)) {
                    continue;
                }
                const std::size_t index = static_cast<std::size_t>(row) * side + column;
                const glm::dvec3 candidateDirection = wetPatch.cellDirectionsUnit[index];
                if (computeSphericalChordArcMeters(evolvedTileA->centerDirectionUnit, candidateDirection,
                                                   radiusMeters) >= unblendedDiscRadiusMeters ||
                    computeSphericalChordArcMeters(wetBCenterDirection, candidateDirection, radiusMeters) >=
                        unblendedDiscRadiusMeters) {
                    continue;
                }
                const double cellTemperature = wetPatch.cellSkinTemperaturesKelvin[index];
                const double maxNeighborContrast = std::max({
                    std::abs(cellTemperature - wetPatch.cellSkinTemperaturesKelvin[index - 1U]),
                    std::abs(cellTemperature - wetPatch.cellSkinTemperaturesKelvin[index + 1U]),
                    std::abs(cellTemperature - wetPatch.cellSkinTemperaturesKelvin[index - side]),
                    std::abs(cellTemperature - wetPatch.cellSkinTemperaturesKelvin[index + side]),
                });
                if (maxNeighborContrast < bestInteriorContrastKelvin) {
                    bestInteriorContrastKelvin = maxNeighborContrast;
                    trackedProbeDirection = candidateDirection;
                    trackedReferenceKelvin = cellTemperature;
                }
            }
        }
    }
    {
        double referenceElevation = 0.0;
        float referenceTemperature = 0.0f;
        glm::vec3 referenceAlbedo{0.0f};
        if (sampleLocalSurfaceFlowOverlay(*evolvedTileA->snapshot, trackedProbeDirection, 0.0, 280.0f, glm::vec3{0.2f},
                                          referenceElevation, referenceTemperature, referenceAlbedo)) {
            trackedReferenceKelvin = static_cast<double>(referenceTemperature);
        }
    }

    std::vector<double> walkOffsetsMeters;
    // Fine 0.5 m steps back and forth directly across the shoreline (0 m), plus full traversal into the dry neighbor
    // tile.
    for (double offsetMeters = -3.0; offsetMeters <= 3.0; offsetMeters += 0.5) {
        walkOffsetsMeters.push_back(offsetMeters);
    }
    for (double offsetMeters = 2.5; offsetMeters >= -3.0; offsetMeters -= 0.5) {
        walkOffsetsMeters.push_back(offsetMeters);
    }
    for (double offsetMeters = 0.0; offsetMeters <= 120.0; offsetMeters += 8.0) {
        walkOffsetsMeters.push_back(offsetMeters);
    }
    for (double offsetMeters = 112.0; offsetMeters >= -14.0; offsetMeters -= 8.0) {
        walkOffsetsMeters.push_back(offsetMeters);
    }
    const auto trySampleResidentLakeFromDrySnapshot = [&](const LocalSurfaceFlowSnapshot& drySnapshot,
                                                          const LocalSurfaceFlowPatch& wetPatch) -> bool {
        const double unblendedLimitMeters = drySnapshot.halfExtentMeters - drySnapshot.edgeBlendMarginMeters - 1.0;
        const std::uint32_t side = wetPatch.gridSideCells;
        double bestContrastKelvin = std::numeric_limits<double>::max();
        glm::dvec3 bestDirection{};
        double bestReferenceKelvin = 0.0;
        bool foundCandidate = false;
        for (std::uint32_t row = 1U; row + 1U < side; ++row) {
            for (std::uint32_t column = 1U; column + 1U < side; ++column) {
                if (!isSurroundedLakeCell(wetPatch, row, column, 0.005, true)) {
                    continue;
                }
                const std::size_t index = static_cast<std::size_t>(row) * side + column;
                glm::dvec2 localMeters{};
                if (!projectDirectionOntoLocalFlowPatch(drySnapshot, wetPatch.cellDirectionsUnit[index], localMeters) ||
                    std::hypot(localMeters.x, localMeters.y) >= unblendedLimitMeters) {
                    continue;
                }
                const double cellTemperatureKelvin = wetPatch.cellSkinTemperaturesKelvin[index];
                const double contrastKelvin = std::max({
                    std::abs(cellTemperatureKelvin - wetPatch.cellSkinTemperaturesKelvin[index - 1U]),
                    std::abs(cellTemperatureKelvin - wetPatch.cellSkinTemperaturesKelvin[index + 1U]),
                    std::abs(cellTemperatureKelvin - wetPatch.cellSkinTemperaturesKelvin[index - side]),
                    std::abs(cellTemperatureKelvin - wetPatch.cellSkinTemperaturesKelvin[index + side]),
                });
                if (contrastKelvin < bestContrastKelvin) {
                    bestContrastKelvin = contrastKelvin;
                    bestDirection = wetPatch.cellDirectionsUnit[index];
                    bestReferenceKelvin = cellTemperatureKelvin;
                    foundCandidate = true;
                }
            }
        }
        if (!foundCandidate) {
            return false;
        }
        double dryProbeElevation = 0.0;
        float dryProbeTemperature = 0.0f;
        glm::vec3 dryProbeAlbedo{0.0f};
        if (!sampleLocalSurfaceFlowOverlay(drySnapshot, bestDirection, 0.0, 280.0f, glm::vec3{0.2f}, dryProbeElevation,
                                           dryProbeTemperature, dryProbeAlbedo)) {
            return false;
        }
        sampledLakeFromDryNeighborTile = true;
        sampledDryNeighborLakeTemperatureKelvin = static_cast<double>(dryProbeTemperature);
        dryNeighborRimDifferenceKelvin = std::abs(sampledDryNeighborLakeTemperatureKelvin - bestReferenceKelvin);
        return true;
    };

    for (const double offsetMeters : walkOffsetsMeters) {
        const glm::dvec3 walkerDirection =
            glm::normalize(seamShoreDirection + outwardDryNormal * (offsetMeters / radiusMeters));
        auto activeResult = selectOrAcquirePersistentSurfaceFlowTile(store, *lakeWorld, walkerDirection,
                                                                     store.sessionElapsedSeconds, false, &workQueue);
        if (!activeResult) {
            return false;
        }
        const LocalSurfaceFlowPatch* activePatch = *activeResult;
        if (!activePatch->hasActiveMobileFlow) {
            if (!activePatch->hasActiveNeighborhoodFlow) {
                if (offsetMeters <= 70.0) {
                    allWalkingStepsRemainedAttached = false;
                }
                continue;
            }
            visitedFullyDryNeighborTile = true;
            if (!activePatch->snapshot || activePatch->snapshot->ambientOnly) {
                allWalkingStepsRemainedAttached = false;
                continue;
            }
            if (!sampledLakeFromDryNeighborTile) {
                for (const auto& [residentKey, residentEntry] : store.tiles) {
                    static_cast<void>(residentKey);
                    if (residentEntry.patch.hasActiveMobileFlow &&
                        trySampleResidentLakeFromDrySnapshot(*activePatch->snapshot, residentEntry.patch)) {
                        break;
                    }
                }
            }
        } else if (!activePatch->snapshot || activePatch->snapshot->ambientOnly) {
            allWalkingStepsRemainedAttached = false;
            continue;
        }
        glm::dvec2 probeLocalMeters{};
        if (projectDirectionOntoLocalFlowPatch(*activePatch->snapshot, trackedProbeDirection, probeLocalMeters) &&
            std::hypot(probeLocalMeters.x, probeLocalMeters.y) <
                (activePatch->snapshot->halfExtentMeters - activePatch->snapshot->edgeBlendMarginMeters - 1.0)) {
            double probeElevation = 0.0;
            float probeTemperature = 0.0f;
            glm::vec3 probeAlbedo{0.0f};
            if (sampleLocalSurfaceFlowOverlay(*activePatch->snapshot, trackedProbeDirection, 0.0, 280.0f,
                                              glm::vec3{0.2f}, probeElevation, probeTemperature, probeAlbedo)) {
                if (!activePatch->hasActiveMobileFlow) {
                    sampledLakeFromDryNeighborTile = true;
                    sampledDryNeighborLakeTemperatureKelvin = static_cast<double>(probeTemperature);
                }
                maximumLakeWalkingStrobeKelvin =
                    std::max(maximumLakeWalkingStrobeKelvin,
                             std::abs(static_cast<double>(probeTemperature) - trackedReferenceKelvin));
            }
        }
    }

    // Also directly verify standing on the 100% dry edge-adjacent neighbor tile (edgeDryTileKey) keeps live flow
    // attached via its 3 x 3 Moore neighborhood and renders the cooled interior lava lake inside its unblended disc.
    if (!sampledLakeFromDryNeighborTile) {
        const glm::dvec3 edgeDryCenter = computeWorldSurfaceFlowTileCenterDirection(edgeDryTileKey, radiusMeters);
        const glm::dvec3 edgeWetProbe =
            glm::normalize(edgeDryShoreDirection - edgeDryOutwardNormal * (10.0 / radiusMeters));
        auto dryStandingResult = selectOrAcquirePersistentSurfaceFlowTile(
            store, *lakeWorld, edgeDryCenter, store.sessionElapsedSeconds, false, &workQueue);
        if (dryStandingResult && !(*dryStandingResult)->hasActiveMobileFlow &&
            (*dryStandingResult)->hasActiveNeighborhoodFlow && (*dryStandingResult)->snapshot &&
            !(*dryStandingResult)->snapshot->ambientOnly) {
            visitedFullyDryNeighborTile = true;
            const WorldSurfaceFlowTileKey edgeWetOwnerKey =
                quantizeWorldSurfaceFlowTileKey(lakeWorld->runIdentity, matterRevision, edgeWetProbe, radiusMeters);
            if (const auto wetIterator = store.tiles.find(edgeWetOwnerKey);
                wetIterator != store.tiles.end() && wetIterator->second.patch.hasActiveMobileFlow) {
                static_cast<void>(
                    trySampleResidentLakeFromDrySnapshot(*(*dryStandingResult)->snapshot, wetIterator->second.patch));
            }
        }
    }

    // Return directly to lakeSideProbeA and verify A -> B -> A bit-exact camera independence.
    auto returnedResult = selectOrAcquirePersistentSurfaceFlowTile(store, *lakeWorld, lakeSideProbeA,
                                                                   store.sessionElapsedSeconds, false, &workQueue);
    if (!returnedResult) {
        return false;
    }
    PersistentSurfaceFlowStore freshStore{};
    synchronizePersistentSurfaceFlowStoreSession(freshStore, lakeWorld->runIdentity, matterRevision);
    auto freshTile = selectOrAcquirePersistentSurfaceFlowTile(freshStore, *lakeWorld, lakeSideProbeA,
                                                              store.sessionElapsedSeconds, false, &workQueue);
    if (!freshTile || !(*freshTile)->hasActiveMobileFlow) {
        return false;
    }
    const LocalSurfaceFlowPatch* returnedWetA = *returnedResult;
    bool cameraIndependenceBitwiseExact = returnedWetA != nullptr && returnedWetA->tileKey == (*freshTile)->tileKey &&
                                          returnedWetA->state.cells.size() == (*freshTile)->state.cells.size();
    double maximumCameraDepthDifferenceMeters = 0.0;
    double maximumCameraTemperatureDifferenceKelvin = 0.0;
    if (cameraIndependenceBitwiseExact) {
        for (std::size_t cellIndex = 0U; cellIndex < returnedWetA->state.cells.size(); ++cellIndex) {
            maximumCameraDepthDifferenceMeters = std::max(
                maximumCameraDepthDifferenceMeters, std::abs(returnedWetA->state.cells[cellIndex].mobileDepthMeters -
                                                             (*freshTile)->state.cells[cellIndex].mobileDepthMeters));
            maximumCameraTemperatureDifferenceKelvin =
                std::max(maximumCameraTemperatureDifferenceKelvin,
                         std::abs(returnedWetA->cellSkinTemperaturesKelvin[cellIndex] -
                                  (*freshTile)->cellSkinTemperaturesKelvin[cellIndex]));
            if (returnedWetA->state.cells[cellIndex].mobileDepthMeters !=
                    (*freshTile)->state.cells[cellIndex].mobileDepthMeters ||
                returnedWetA->cellSkinTemperaturesKelvin[cellIndex] !=
                    (*freshTile)->cellSkinTemperaturesKelvin[cellIndex]) {
                cameraIndependenceBitwiseExact = false;
            }
        }
    }

    // 3. Verify sharp 0.5 m wet/dry shoreline gating in sampleLocalSurfaceFlowOverlay (wet >= 1450 K, dry 0.5 m <= 350
    // K).
    LocalSurfaceFlowSnapshot shorelineSnapshot{};
    shorelineSnapshot.centerDirectionUnit = {0.0, 1.0, 0.0};
    shorelineSnapshot.eastAxisUnit = {1.0, 0.0, 0.0};
    shorelineSnapshot.southAxisUnit = {0.0, 0.0, 1.0};
    shorelineSnapshot.planetRadiusMeters = radiusMeters;
    shorelineSnapshot.minimumNormalDot = 0.9;
    shorelineSnapshot.gridSideCells = 16U;
    shorelineSnapshot.cellSpacingMeters = 2.0;
    shorelineSnapshot.halfExtentMeters = 16.0;
    shorelineSnapshot.edgeBlendMarginMeters = 2.0;
    shorelineSnapshot.hasActiveMobileFlow = true;
    const std::size_t shorelineCellCount = 16U * 16U;
    shorelineSnapshot.surfaceElevationMeters.assign(shorelineCellCount, 0.0);
    shorelineSnapshot.temperatureKelvin.assign(shorelineCellCount, 280.0f);
    shorelineSnapshot.liquidMassFraction.assign(shorelineCellCount, 0.0f);
    shorelineSnapshot.mobileDepthMeters.assign(shorelineCellCount, 0.0f);
    shorelineSnapshot.accretedBedThicknessMeters.assign(shorelineCellCount, 0.0f);
    shorelineSnapshot.matteAlbedoRgb.assign(shorelineCellCount, glm::vec3{0.42f, 0.38f, 0.34f});
    for (std::uint32_t row = 0U; row < 16U; ++row) {
        for (std::uint32_t column = 0U; column < 8U; ++column) {
            const std::size_t index = static_cast<std::size_t>(row) * 16U + column;
            shorelineSnapshot.temperatureKelvin[index] = 1520.0f;
            shorelineSnapshot.liquidMassFraction[index] = 0.85f;
            shorelineSnapshot.mobileDepthMeters[index] = 0.5f;
            shorelineSnapshot.matteAlbedoRgb[index] = glm::vec3{0.06f, 0.05f, 0.05f};
        }
    }
    const glm::dvec3 wetInsideShore = glm::normalize(glm::dvec3{-0.5 / radiusMeters, 1.0, 0.0});
    const glm::dvec3 dryOutsideShore = glm::normalize(glm::dvec3{0.5 / radiusMeters, 1.0, 0.0});
    double unusedElevation = 0.0;
    float sharpWetTemperature = 0.0f;
    float sharpDryTemperature = 0.0f;
    glm::vec3 unusedAlbedo{0.0f};
    const bool shorelineSampled =
        sampleLocalSurfaceFlowOverlay(shorelineSnapshot, wetInsideShore, 0.0, 280.0f, glm::vec3{0.42f}, unusedElevation,
                                      sharpWetTemperature, unusedAlbedo) &&
        sampleLocalSurfaceFlowOverlay(shorelineSnapshot, dryOutsideShore, 0.0, 280.0f, glm::vec3{0.42f},
                                      unusedElevation, sharpDryTemperature, unusedAlbedo);

    std::printf(
        "  [4G6b1-lava-lake-seam-strobe] neighborDomainB=%d wetA=%.1f K wetB=%.1f K seamDiff=%.2f K | "
        "visitedDryNeighbor=%d sampledFromDry=%d dryLakeT=%.1f K (rimDiff=%.1f K) attached=%d walkStrobe=%.4f K | "
        "sharpShore(wet=%.1f K dry0.5m=%.1f K) | A->B->A(dH=%.6f m dT=%.6f K bit=%d)\n",
        neighborDomainBJointlyResident ? 1 : 0, static_cast<double>(temperatureWetA),
        static_cast<double>(temperatureWetB), crossSeamLakeTemperatureDifferenceKelvin,
        visitedFullyDryNeighborTile ? 1 : 0, sampledLakeFromDryNeighborTile ? 1 : 0,
        sampledDryNeighborLakeTemperatureKelvin, dryNeighborRimDifferenceKelvin,
        allWalkingStepsRemainedAttached ? 1 : 0, maximumLakeWalkingStrobeKelvin,
        static_cast<double>(sharpWetTemperature), static_cast<double>(sharpDryTemperature),
        maximumCameraDepthDifferenceMeters, maximumCameraTemperatureDifferenceKelvin,
        cameraIndependenceBitwiseExact ? 1 : 0);

    return neighborDomainBJointlyResident && crossSeamLakeTemperatureDifferenceKelvin < 40.0 &&
           static_cast<double>(temperatureWetA) > 1150.0 && visitedFullyDryNeighborTile &&
           sampledLakeFromDryNeighborTile && sampledDryNeighborLakeTemperatureKelvin > 1050.0 &&
           dryNeighborRimDifferenceKelvin < 65.0 && allWalkingStepsRemainedAttached &&
           maximumLakeWalkingStrobeKelvin < 5.0 && shorelineSampled &&
           static_cast<double>(sharpWetTemperature) >= 1450.0 && static_cast<double>(sharpDryTemperature) <= 350.0 &&
           cameraIndependenceBitwiseExact;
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
    const bool convectiveCrustPassed = checkMagmaOceanConvectiveCrustAndRiftsContract(*sharedWorld, workQueue);
    const bool lavaLakePassed = checkLocalizedLavaLakeWalkingZeroStrobeAndZeroSquareSeam(*sharedWorld, workQueue);
    return albedoParityPassed && ambientPassed && walkingPassed && seamPassed && strobePassed &&
           convectiveCrustPassed && lavaLakePassed;
}

} // namespace derivean::engine::test
