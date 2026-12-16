#include "surface-flow/LocalSurfaceFlowPatchTests.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-archive/fn/ComputeSha256Digest.hpp"
#include "planet-file/fn/PlanetFile.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/ArchivePersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/SamplePersistentSurfaceFlow.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace surfaceFlowPatch;
using namespace simulation::surfaceFlow;

struct PulseTransmissionMetrics {
    double maximumDonorAdjacentHeightDifferenceMeters = 0.0;
    double maximumReceiverHeightDifferenceMeters = 0.0;
    double maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond = 0.0;
    std::uint32_t peakReceiverRow = 0U;
    std::uint32_t peakReceiverColumn = 0U;
    double firstTileSeamVolumeCubicMeters = 0.0;
    double secondTileSeamVolumeCubicMeters = 0.0;
    double seamVolumeMismatchCubicMeters = 0.0;
    double maximumTileVolumeBalanceErrorCubicMeters = 0.0;
};

[[nodiscard]] bool stepStoreSubsteps(PersistentSurfaceFlowStore& store, simulation::time::SimulationClock initialClock,
                                     int stepCount, double substepSeconds, core::WorkQueue& workQueue) {
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        const auto clock = simulation::time::advanceSimulationClock(initialClock, store.sessionElapsedSeconds);
        if (!stepActivePersistentSurfaceFlowTile(store, clock, substepSeconds, &workQueue)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool compareTilesBitwise(const LocalSurfaceFlowPatch& first,
                                       const LocalSurfaceFlowPatch& second) noexcept {
    if (first.state.cells.size() != second.state.cells.size() ||
        first.cellSkinTemperaturesKelvin.size() != second.cellSkinTemperaturesKelvin.size() ||
        first.state.edgeUnitDischargesSquareMetersPerSecond.size() !=
            second.state.edgeUnitDischargesSquareMetersPerSecond.size() ||
        first.completedCanonicalSubsteps != second.completedCanonicalSubsteps ||
        first.cumulativeLedger.substepCount != second.cumulativeLedger.substepCount ||
        std::bit_cast<std::uint64_t>(first.cumulativeLedger.radiatedEnergyJoules) !=
            std::bit_cast<std::uint64_t>(second.cumulativeLedger.radiatedEnergyJoules) ||
        std::bit_cast<std::uint64_t>(first.cumulativeLedger.boundaryVolumeFluxCubicMeters) !=
            std::bit_cast<std::uint64_t>(second.cumulativeLedger.boundaryVolumeFluxCubicMeters)) {
        return false;
    }
    for (std::size_t index = 0U; index < first.state.cells.size(); ++index) {
        const auto& firstCell = first.state.cells[index];
        const auto& secondCell = second.state.cells[index];
        if (std::bit_cast<std::uint64_t>(firstCell.bedElevationMeters) !=
                std::bit_cast<std::uint64_t>(secondCell.bedElevationMeters) ||
            std::bit_cast<std::uint64_t>(firstCell.mobileDepthMeters) !=
                std::bit_cast<std::uint64_t>(secondCell.mobileDepthMeters) ||
            std::bit_cast<std::uint64_t>(firstCell.accretedBedThicknessMeters) !=
                std::bit_cast<std::uint64_t>(secondCell.accretedBedThicknessMeters) ||
            std::bit_cast<std::uint64_t>(firstCell.temperatureKelvin) !=
                std::bit_cast<std::uint64_t>(secondCell.temperatureKelvin) ||
            std::bit_cast<std::uint64_t>(first.cellSkinTemperaturesKelvin[index]) !=
                std::bit_cast<std::uint64_t>(second.cellSkinTemperaturesKelvin[index])) {
            return false;
        }
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < first.state.edgeUnitDischargesSquareMetersPerSecond.size();
         ++edgeIndex) {
        if (std::bit_cast<std::uint64_t>(first.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex]) !=
            std::bit_cast<std::uint64_t>(second.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex])) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool runOneCubicMeterPulseExperiment(const planetRun::Snapshot& world, glm::dvec3 donorDirection,
                                                   glm::dvec3 receiverDirection, std::uint32_t sourceRow,
                                                   std::uint32_t sourceColumn, std::uint32_t targetRow,
                                                   std::uint32_t targetColumn, std::uint32_t adjacentDonorRow,
                                                   std::uint32_t adjacentDonorColumn, int stepCount,
                                                   bool makeSeamImpermeable, bool buildDrySolidWallOnReceiver,
                                                   core::WorkQueue& workQueue, PulseTransmissionMetrics& metricsOut) {
    const auto initialClock = world.sample->time.elapsedSeconds.toSimulationClock();
    const double radiusMeters = world.reference.meanSurfaceRadiusMeters;

    PersistentSurfaceFlowStore controlStore{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(controlStore, world, donorDirection, 0.0, false, &workQueue)) {
        return false;
    }
    const WorldSurfaceFlowTileKey donorKey = quantizeWorldSurfaceFlowTileKey(
        world.runIdentity, world.sample->matter->fields->revision, donorDirection, radiusMeters);
    const WorldSurfaceFlowTileKey receiverKey = quantizeWorldSurfaceFlowTileKey(
        world.runIdentity, world.sample->matter->fields->revision, receiverDirection, radiusMeters);
    if (!controlStore.tiles.contains(donorKey) || !controlStore.tiles.contains(receiverKey) ||
        donorKey == receiverKey) {
        std::fprintf(stderr, "[coupled-domain-test] Donor and receiver tiles are not co-present in same domain!\n");
        return false;
    }

    const WorldSurfaceFlowTileKey firstKey = donorKey < receiverKey ? donorKey : receiverKey;
    const WorldSurfaceFlowTileKey secondKey = donorKey < receiverKey ? receiverKey : donorKey;
    const auto seamDescriptor = resolveSharedTileSeamDescriptor(firstKey, secondKey, radiusMeters);
    if (!seamDescriptor) {
        std::fprintf(stderr, "[coupled-domain-test] Failed to resolve shared seam descriptor!\n");
        return false;
    }

    if (makeSeamImpermeable) {
        // Isolate receiverKey completely with impermeable walls on all four borders so no wrap-around wave path exists.
        controlStore.tiles.at(receiverKey).patch.impermeableBorderMask = 0x0FU;
        controlStore.tiles.at(donorKey).patch.impermeableBorderMask |= tileBorderMaskBit(
            (donorKey == firstKey) ? seamDescriptor->firstTileBorderSide : seamDescriptor->secondTileBorderSide);
    }
    if (buildDrySolidWallOnReceiver) {
        // Surround receiverKey on all four borders with a dry +1000 m solid rock dike so no liquid path crosses into
        // it.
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
    const std::size_t sourceCellIndex = static_cast<std::size_t>(sourceRow) * side + sourceColumn;
    const std::size_t targetCellIndex = static_cast<std::size_t>(targetRow) * side + targetColumn;
    donorPatch.state.cells[sourceCellIndex].mobileDepthMeters -=
        1.0 / donorPatch.sharedGraph->cellAreasSquareMeters[sourceCellIndex];
    donorPatch.state.cells[targetCellIndex].mobileDepthMeters +=
        1.0 / donorPatch.sharedGraph->cellAreasSquareMeters[targetCellIndex];

    const auto computeTotalTileVolume = [](const LocalSurfaceFlowPatch& patch) noexcept {
        world::CompensatedSum sum{};
        for (std::size_t index = 0U; index < patch.state.cells.size(); ++index) {
            const auto& cell = patch.state.cells[index];
            world::accumulate(sum, (cell.mobileDepthMeters + cell.accretedBedThicknessMeters) *
                                       patch.sharedGraph->cellAreasSquareMeters[index]);
        }
        return world::combined(sum);
    };
    const double initialFirstVolume = computeTotalTileVolume(perturbedStore.tiles.at(firstKey).patch);
    const double initialSecondVolume = computeTotalTileVolume(perturbedStore.tiles.at(secondKey).patch);

    metricsOut = {};
    const std::size_t adjacentCellIndex = static_cast<std::size_t>(adjacentDonorRow) * side + adjacentDonorColumn;
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        const auto clock = simulation::time::advanceSimulationClock(initialClock, controlStore.sessionElapsedSeconds);
        if (!stepActivePersistentSurfaceFlowTile(controlStore, clock, 0.05, &workQueue) ||
            !stepActivePersistentSurfaceFlowTile(perturbedStore, clock, 0.05, &workQueue)) {
            return false;
        }
        const auto& controlDonor = controlStore.tiles.at(donorKey).patch;
        const auto& perturbedDonor = perturbedStore.tiles.at(donorKey).patch;
        const double adjacentDifference = std::abs((perturbedDonor.state.cells[adjacentCellIndex].bedElevationMeters +
                                                    perturbedDonor.state.cells[adjacentCellIndex].mobileDepthMeters) -
                                                   (controlDonor.state.cells[adjacentCellIndex].bedElevationMeters +
                                                    controlDonor.state.cells[adjacentCellIndex].mobileDepthMeters));
        metricsOut.maximumDonorAdjacentHeightDifferenceMeters =
            std::max(metricsOut.maximumDonorAdjacentHeightDifferenceMeters, adjacentDifference);

        const auto& controlReceiver = controlStore.tiles.at(receiverKey).patch;
        const auto& perturbedReceiver = perturbedStore.tiles.at(receiverKey).patch;
        for (std::size_t index = 0U; index < controlReceiver.state.cells.size(); ++index) {
            const double heightDifference = std::abs((perturbedReceiver.state.cells[index].bedElevationMeters +
                                                      perturbedReceiver.state.cells[index].mobileDepthMeters) -
                                                     (controlReceiver.state.cells[index].bedElevationMeters +
                                                      controlReceiver.state.cells[index].mobileDepthMeters));
            if (heightDifference > metricsOut.maximumReceiverHeightDifferenceMeters) {
                metricsOut.maximumReceiverHeightDifferenceMeters = heightDifference;
                metricsOut.peakReceiverRow = static_cast<std::uint32_t>(index / side);
                metricsOut.peakReceiverColumn = static_cast<std::uint32_t>(index % side);
            }
        }
        for (std::size_t edgeIndex = 0U;
             edgeIndex < controlReceiver.state.edgeUnitDischargesSquareMetersPerSecond.size(); ++edgeIndex) {
            const double fluxDifference =
                std::abs(perturbedReceiver.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] -
                         controlReceiver.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex]);
            metricsOut.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond =
                std::max(metricsOut.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond, fluxDifference);
        }
    }

    const double finalFirstVolume = computeTotalTileVolume(perturbedStore.tiles.at(firstKey).patch);
    const double finalSecondVolume = computeTotalTileVolume(perturbedStore.tiles.at(secondKey).patch);
    const double firstBalanceError =
        std::abs((finalFirstVolume - initialFirstVolume) -
                 perturbedStore.tiles.at(firstKey).patch.cumulativeLedger.boundaryVolumeFluxCubicMeters);
    const double secondBalanceError =
        std::abs((finalSecondVolume - initialSecondVolume) -
                 perturbedStore.tiles.at(secondKey).patch.cumulativeLedger.boundaryVolumeFluxCubicMeters);
    metricsOut.maximumTileVolumeBalanceErrorCubicMeters = std::max(firstBalanceError, secondBalanceError);

    world::CompensatedSum firstSeamSum{};
    world::CompensatedSum secondSeamSum{};
    if (const auto historyIterator = perturbedStore.seamFluxHistories.find(seamDescriptor->seamKey);
        historyIterator != perturbedStore.seamFluxHistories.end()) {
        for (const auto& record : historyIterator->second) {
            for (const double flux : record.edgeVolumeFluxesCubicMeters) {
                world::accumulate(firstSeamSum, -flux);
                world::accumulate(secondSeamSum, flux);
            }
        }
    }
    metricsOut.firstTileSeamVolumeCubicMeters = world::combined(firstSeamSum);
    metricsOut.secondTileSeamVolumeCubicMeters = world::combined(secondSeamSum);
    metricsOut.seamVolumeMismatchCubicMeters =
        std::abs(metricsOut.firstTileSeamVolumeCubicMeters + metricsOut.secondTileSeamVolumeCubicMeters);
    return true;
}

bool checkFourFAuditOneCubicMeterPulseAndExactSeamConservation(const planetRun::Snapshot& world,
                                                               core::WorkQueue& workQueue) {
    const double radiusMeters = world.reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteA{1.0, 0.0, 0.0};
    const WorldSurfaceFlowTileKey keyA =
        quantizeWorldSurfaceFlowTileKey(world.runIdentity, world.sample->matter->fields->revision, siteA, radiusMeters);
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalWorldTileTangentFrame(keyA, siteA, eastAxis, southAxis);
    const glm::dvec3 siteB = glm::normalize(siteA + eastAxis * (128.0 / radiusMeters));

    // 1. Forward 1 m^3 pulse A -> B over 2 s (40 steps) and 10 s (200 steps): exact audit 4F reproducer.
    PulseTransmissionMetrics forwardTwoSeconds{};
    PulseTransmissionMetrics forwardTenSeconds{};
    PulseTransmissionMetrics reverseTwoSeconds{};
    PulseTransmissionMetrics impermeableMaskControl{};
    PulseTransmissionMetrics drySolidWallControl{};
    if (!runOneCubicMeterPulseExperiment(world, siteA, siteB, 32U, 43U, 32U, 63U, 32U, 62U, 40, false, false, workQueue,
                                         forwardTwoSeconds) ||
        !runOneCubicMeterPulseExperiment(world, siteA, siteB, 32U, 43U, 32U, 63U, 32U, 62U, 200, false, false,
                                         workQueue, forwardTenSeconds) ||
        !runOneCubicMeterPulseExperiment(world, siteB, siteA, 32U, 20U, 32U, 0U, 32U, 1U, 40, false, false, workQueue,
                                         reverseTwoSeconds) ||
        !runOneCubicMeterPulseExperiment(world, siteA, siteB, 32U, 43U, 32U, 63U, 32U, 62U, 40, true, false, workQueue,
                                         impermeableMaskControl) ||
        !runOneCubicMeterPulseExperiment(world, siteA, siteB, 32U, 43U, 32U, 63U, 32U, 62U, 40, false, true, workQueue,
                                         drySolidWallControl)) {
        return false;
    }

    std::printf("  [4R3-pulse A->B 2s] dH_A(62)=%.3f cm dH_B=%.3f cm dQ_B=%.5f m^2/s seam=(%+.2f, %+.2f) sum=%.3e m^3 "
                "balErr=%.3e m^3\n",
                forwardTwoSeconds.maximumDonorAdjacentHeightDifferenceMeters * 100.0,
                forwardTwoSeconds.maximumReceiverHeightDifferenceMeters * 100.0,
                forwardTwoSeconds.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond,
                forwardTwoSeconds.firstTileSeamVolumeCubicMeters, forwardTwoSeconds.secondTileSeamVolumeCubicMeters,
                forwardTwoSeconds.seamVolumeMismatchCubicMeters,
                forwardTwoSeconds.maximumTileVolumeBalanceErrorCubicMeters);
    std::printf("  [4R3-pulse A->B 10s] seam=(%+.2f, %+.2f) sum=%.3e m^3 balErr=%.3e m^3\n",
                forwardTenSeconds.firstTileSeamVolumeCubicMeters, forwardTenSeconds.secondTileSeamVolumeCubicMeters,
                forwardTenSeconds.seamVolumeMismatchCubicMeters,
                forwardTenSeconds.maximumTileVolumeBalanceErrorCubicMeters);
    std::printf("  [4R3-pulse B->A 2s] dH_B(1)=%.3f cm dH_A=%.3f cm dQ_A=%.5f m^2/s sum=%.3e m^3\n",
                reverseTwoSeconds.maximumDonorAdjacentHeightDifferenceMeters * 100.0,
                reverseTwoSeconds.maximumReceiverHeightDifferenceMeters * 100.0,
                reverseTwoSeconds.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond,
                reverseTwoSeconds.seamVolumeMismatchCubicMeters);
    std::printf(
        "  [4R3-impermeable] mask_dH_B=%.3e m mask_dQ_B=%.3e m^2/s | dryWall_dH_B=%.3e m dryWall_dQ_B=%.3e m^2/s\n",
        impermeableMaskControl.maximumReceiverHeightDifferenceMeters,
        impermeableMaskControl.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond,
        drySolidWallControl.maximumReceiverHeightDifferenceMeters,
        drySolidWallControl.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond);

    return forwardTwoSeconds.maximumReceiverHeightDifferenceMeters > 0.01 &&
           forwardTwoSeconds.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond > 0.05 &&
           forwardTwoSeconds.seamVolumeMismatchCubicMeters < 1.0e-10 &&
           forwardTwoSeconds.maximumTileVolumeBalanceErrorCubicMeters < 1.0e-9 &&
           forwardTenSeconds.seamVolumeMismatchCubicMeters < 1.0e-10 &&
           forwardTenSeconds.maximumTileVolumeBalanceErrorCubicMeters < 1.0e-9 &&
           reverseTwoSeconds.maximumReceiverHeightDifferenceMeters > 0.01 &&
           reverseTwoSeconds.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond > 0.05 &&
           reverseTwoSeconds.seamVolumeMismatchCubicMeters < 1.0e-10 &&
           impermeableMaskControl.maximumReceiverHeightDifferenceMeters == 0.0 &&
           impermeableMaskControl.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond == 0.0 &&
           drySolidWallControl.maximumReceiverHeightDifferenceMeters == 0.0 &&
           drySolidWallControl.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond == 0.0;
}

bool checkRotatedCubeFaceSeamPulseConservationAndCameraInvariance(const planetRun::Snapshot& world,
                                                                  core::WorkQueue& workQueue) {
    const double radiusMeters = world.reference.meanSurfaceRadiusMeters;
    const auto initialClock = world.sample->time.elapsedSeconds.toSimulationClock();
    // Place probes 0.5 mm inside each cube face so both quantize to the outermost +/-maximumIndex seam tiles
    // regardless of the planet's exact radius modulo the 128 m world tile stride.
    const double faceOffsetRadians = 1.0e-3 / radiusMeters;

    // 1. +X (face 0) <-> +Z (face 4): West border of face 0 <-> East border of face 4, both directions.
    const glm::dvec3 faceZeroWestSite = glm::normalize(glm::dvec3{1.0, 0.0, 1.0 - faceOffsetRadians});
    const glm::dvec3 faceFourEastSite = glm::normalize(glm::dvec3{1.0 - faceOffsetRadians, 0.0, 1.0});
    PulseTransmissionMetrics faceZeroToFour{};
    PulseTransmissionMetrics faceFourToZero{};
    if (!runOneCubicMeterPulseExperiment(world, faceZeroWestSite, faceFourEastSite, 32U, 20U, 32U, 0U, 32U, 1U, 40,
                                         false, false, workQueue, faceZeroToFour) ||
        !runOneCubicMeterPulseExperiment(world, faceFourEastSite, faceZeroWestSite, 32U, 43U, 32U, 63U, 32U, 62U, 40,
                                         false, false, workQueue, faceFourToZero)) {
        return false;
    }

    // 2. +X (face 0) <-> +Y (face 2): 90-degree rotated AND reversed border (face 0 North col=17 <-> face 2 East
    // row=63-17=46).
    const glm::dvec3 faceZeroNorthSite = glm::normalize(glm::dvec3{1.0, 1.0 - faceOffsetRadians, 0.0});
    const glm::dvec3 faceTwoEastSite = glm::normalize(glm::dvec3{1.0 - faceOffsetRadians, 1.0, 0.0});
    PulseTransmissionMetrics faceZeroToTwo{};
    PulseTransmissionMetrics faceTwoToZero{};
    if (!runOneCubicMeterPulseExperiment(world, faceZeroNorthSite, faceTwoEastSite, 20U, 17U, 0U, 17U, 1U, 17U, 40,
                                         false, false, workQueue, faceZeroToTwo) ||
        !runOneCubicMeterPulseExperiment(world, faceTwoEastSite, faceZeroNorthSite, 46U, 43U, 46U, 63U, 46U, 62U, 40,
                                         false, false, workQueue, faceTwoToZero)) {
        return false;
    }

    // Verify camera-route invariance across the 90-degree rotated face 0 <-> face 2 seam.
    PersistentSurfaceFlowStore directStore{};
    PersistentSurfaceFlowStore visitStore{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(directStore, world, faceZeroNorthSite, 0.0, false, &workQueue) ||
        !selectOrAcquirePersistentSurfaceFlowTile(visitStore, world, faceZeroNorthSite, 0.0, false, &workQueue) ||
        !selectOrAcquirePersistentSurfaceFlowTile(visitStore, world, faceTwoEastSite, 0.0, false, &workQueue) ||
        !selectOrAcquirePersistentSurfaceFlowTile(visitStore, world, faceZeroNorthSite, 0.0, false, &workQueue) ||
        !stepStoreSubsteps(directStore, initialClock, 40, 0.05, workQueue) ||
        !stepStoreSubsteps(visitStore, initialClock, 40, 0.05, workQueue)) {
        return false;
    }
    const bool rotatedCameraInvariant = compareTilesBitwise(*activePersistentSurfaceFlowTile(directStore),
                                                            *activePersistentSurfaceFlowTile(visitStore));

    std::printf("  [4R3-cube-seam 0<->4] 0->4 dH=%.3f cm dQ=%.4f sum=%.2e | 4->0 dH=%.3f cm dQ=%.4f sum=%.2e\n",
                faceZeroToFour.maximumReceiverHeightDifferenceMeters * 100.0,
                faceZeroToFour.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond,
                faceZeroToFour.seamVolumeMismatchCubicMeters,
                faceFourToZero.maximumReceiverHeightDifferenceMeters * 100.0,
                faceFourToZero.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond,
                faceFourToZero.seamVolumeMismatchCubicMeters);
    std::printf("  [4R3-cube-seam 0<->2 90deg-rot] 0->2 dH=%.3f cm peak=(r=%u,c=%u) sum=%.2e | 2->0 dH=%.3f cm "
                "peak=(r=%u,c=%u) "
                "sum=%.2e camBitwise=%d\n",
                faceZeroToTwo.maximumReceiverHeightDifferenceMeters * 100.0, faceZeroToTwo.peakReceiverRow,
                faceZeroToTwo.peakReceiverColumn, faceZeroToTwo.seamVolumeMismatchCubicMeters,
                faceTwoToZero.maximumReceiverHeightDifferenceMeters * 100.0, faceTwoToZero.peakReceiverRow,
                faceTwoToZero.peakReceiverColumn, faceTwoToZero.seamVolumeMismatchCubicMeters,
                rotatedCameraInvariant ? 1 : 0);

    return faceZeroToFour.maximumReceiverHeightDifferenceMeters > 0.01 &&
           faceZeroToFour.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond > 0.05 &&
           faceZeroToFour.seamVolumeMismatchCubicMeters < 1.0e-10 &&
           faceFourToZero.maximumReceiverHeightDifferenceMeters > 0.01 &&
           faceFourToZero.maximumReceiverInteriorFluxDifferenceSquareMetersPerSecond > 0.05 &&
           faceFourToZero.seamVolumeMismatchCubicMeters < 1.0e-10 &&
           faceZeroToTwo.maximumReceiverHeightDifferenceMeters > 0.01 && faceZeroToTwo.peakReceiverRow >= 45U &&
           faceZeroToTwo.peakReceiverRow <= 47U && faceZeroToTwo.peakReceiverColumn == 63U &&
           faceZeroToTwo.seamVolumeMismatchCubicMeters < 1.0e-10 &&
           faceTwoToZero.maximumReceiverHeightDifferenceMeters > 0.01 && faceTwoToZero.peakReceiverRow == 0U &&
           faceTwoToZero.peakReceiverColumn >= 16U && faceTwoToZero.peakReceiverColumn <= 18U &&
           faceTwoToZero.seamVolumeMismatchCubicMeters < 1.0e-10 && rotatedCameraInvariant;
}

bool checkPausedPublishedNeighborhoodOverlayStability(const planetRun::Snapshot& world, core::WorkQueue& workQueue) {
    const double radiusMeters = world.reference.meanSurfaceRadiusMeters;
    const auto initialClock = world.sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 siteA{1.0, 0.0, 0.0};
    const WorldSurfaceFlowTileKey keyA =
        quantizeWorldSurfaceFlowTileKey(world.runIdentity, world.sample->matter->fields->revision, siteA, radiusMeters);
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalWorldTileTangentFrame(keyA, siteA, eastAxis, southAxis);

    PersistentSurfaceFlowStore store{};
    auto tileA = selectOrAcquirePersistentSurfaceFlowTile(store, world, siteA, 0.0, false, &workQueue);
    if (!tileA || !stepStoreSubsteps(store, initialClock, 200, 0.05, workQueue) || !(*tileA)->snapshot) {
        return false;
    }

    constexpr std::array<double, 4> probeOffsetsMeters{48.0, 63.5, 65.0, 80.0};
    std::array<double, 4> eastBefore{};
    std::array<double, 4> southBefore{};
    const auto sampleSnapshotElevation = [](const surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot,
                                            glm::dvec3 direction) noexcept {
        double elevation = 0.0;
        float temperature = 0.0f;
        glm::vec3 albedo{0.0f};
        static_cast<void>(surfaceExplorer::sampleLocalSurfaceFlowOverlay(
            snapshot, direction, 0.0, 0.0f, glm::vec3{0.0f}, elevation, temperature, albedo));
        return elevation;
    };
    for (std::size_t index = 0U; index < probeOffsetsMeters.size(); ++index) {
        const double offset = probeOffsetsMeters[index];
        eastBefore[index] =
            sampleSnapshotElevation(*(*tileA)->snapshot, glm::normalize(siteA + eastAxis * (offset / radiusMeters)));
        southBefore[index] =
            sampleSnapshotElevation(*(*tileA)->snapshot, glm::normalize(siteA + southAxis * (offset / radiusMeters)));
    }

    // Visit east neighbor B(+128 m), south neighbor (+128 m), AND distant domain (+400 m) during pause (dt = 0).
    if (!selectOrAcquirePersistentSurfaceFlowTile(store, world,
                                                  glm::normalize(siteA + eastAxis * (128.0 / radiusMeters)),
                                                  store.sessionElapsedSeconds, false, &workQueue) ||
        !selectOrAcquirePersistentSurfaceFlowTile(store, world,
                                                  glm::normalize(siteA + southAxis * (128.0 / radiusMeters)),
                                                  store.sessionElapsedSeconds, false, &workQueue) ||
        !selectOrAcquirePersistentSurfaceFlowTile(store, world,
                                                  glm::normalize(siteA + eastAxis * (400.0 / radiusMeters)),
                                                  store.sessionElapsedSeconds, false, &workQueue)) {
        return false;
    }
    auto returnedA =
        selectOrAcquirePersistentSurfaceFlowTile(store, world, siteA, store.sessionElapsedSeconds, false, &workQueue);
    if (!returnedA || !(*returnedA)->snapshot) {
        return false;
    }

    double maximumEastDifferenceMeters = 0.0;
    double maximumSouthDifferenceMeters = 0.0;
    for (std::size_t index = 0U; index < probeOffsetsMeters.size(); ++index) {
        const double offset = probeOffsetsMeters[index];
        const double eastAfter = sampleSnapshotElevation(*(*returnedA)->snapshot,
                                                         glm::normalize(siteA + eastAxis * (offset / radiusMeters)));
        const double southAfter = sampleSnapshotElevation(*(*returnedA)->snapshot,
                                                          glm::normalize(siteA + southAxis * (offset / radiusMeters)));
        maximumEastDifferenceMeters = std::max(maximumEastDifferenceMeters, std::abs(eastAfter - eastBefore[index]));
        maximumSouthDifferenceMeters =
            std::max(maximumSouthDifferenceMeters, std::abs(southAfter - southBefore[index]));
    }
    std::printf("  [4R3-paused-overlay 48/63.5/65/80m] maxEastDifference=%.6f m maxSouthDifference=%.6f m\n",
                maximumEastDifferenceMeters, maximumSouthDifferenceMeters);
    return maximumEastDifferenceMeters == 0.0 && maximumSouthDifferenceMeters == 0.0;
}

bool checkDeferredSeamFluxHistoryExactOppositeSignReplay(const planetRun::Snapshot& world, core::WorkQueue& workQueue) {
    const double radiusMeters = world.reference.meanSurfaceRadiusMeters;
    const auto initialClock = world.sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 siteA{1.0, 0.0, 0.0};
    const WorldSurfaceFlowTileKey keyA =
        quantizeWorldSurfaceFlowTileKey(world.runIdentity, world.sample->matter->fields->revision, siteA, radiusMeters);
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalWorldTileTangentFrame(keyA, siteA, eastAxis, southAxis);
    const glm::dvec3 siteB = glm::normalize(siteA + eastAxis * (128.0 / radiusMeters));
    const WorldSurfaceFlowTileKey keyB =
        quantizeWorldSurfaceFlowTileKey(world.runIdentity, world.sample->matter->fields->revision, siteB, radiusMeters);

    PersistentSurfaceFlowStore store{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(store, world, siteA, 0.0, false, &workQueue)) {
        return false;
    }
    LocalSurfaceFlowPatch deferredCopyA = store.tiles.at(keyA).patch;
    LocalSurfaceFlowPatch deferredCopyB = store.tiles.at(keyB).patch;
    if (!stepStoreSubsteps(store, initialClock, 40, 0.05, workQueue)) {
        return false;
    }
    const auto descriptor = resolveSharedTileSeamDescriptor(keyA, keyB, radiusMeters);
    if (!descriptor) {
        return false;
    }
    const auto historyIterator = store.seamFluxHistories.find(descriptor->seamKey);
    if (historyIterator == store.seamFluxHistories.end() || historyIterator->second.size() != 40U) {
        return false;
    }

    const DeferredSeamReplayTotals appliedToA =
        applyOppositeSignSeamFluxHistoryToDeferredTile(deferredCopyA, *descriptor, false, historyIterator->second);
    const DeferredSeamReplayTotals appliedToB =
        applyOppositeSignSeamFluxHistoryToDeferredTile(deferredCopyB, *descriptor, true, historyIterator->second);
    const double volumeSum = std::abs(appliedToA.appliedVolumeCubicMeters + appliedToB.appliedVolumeCubicMeters);
    const double massSum = std::abs(appliedToA.appliedMassKilograms + appliedToB.appliedMassKilograms);
    const double bulkEnthalpySum =
        std::abs(appliedToA.appliedBulkEnthalpyJoules + appliedToB.appliedBulkEnthalpyJoules);
    const double skinEnthalpySum =
        std::abs(appliedToA.appliedSkinEnthalpyJoules + appliedToB.appliedSkinEnthalpyJoules);
    std::printf("  [4R3-deferred-seam-replay 40ticks] dV_sum=%.3e m^3 dM_sum=%.3e kg dHbulk_sum=%.3e J "
                "dHskin_sum=%.3e J (|V|=%.2f m^3)\n",
                volumeSum, massSum, bulkEnthalpySum, skinEnthalpySum, std::abs(appliedToB.appliedVolumeCubicMeters));
    return std::abs(appliedToB.appliedVolumeCubicMeters) > 1.0 && volumeSum == 0.0 && massSum == 0.0 &&
           bulkEnthalpySum == 0.0 && skinEnthalpySum == 0.0;
}

bool checkBinaryPersistenceCodecRoundTripAndColdArchiveBudget(const planetRun::Snapshot& world,
                                                              core::WorkQueue& workQueue) {
    const double radiusMeters = world.reference.meanSurfaceRadiusMeters;
    const auto initialClock = world.sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 siteA{1.0, 0.0, 0.0};
    const WorldSurfaceFlowTileKey keyA =
        quantizeWorldSurfaceFlowTileKey(world.runIdentity, world.sample->matter->fields->revision, siteA, radiusMeters);
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalWorldTileTangentFrame(keyA, siteA, eastAxis, southAxis);

    // 1. Evolve across 3 domains so BOTH hot tiles AND cold archived tiles AND seam discharges/histories exist.
    PersistentSurfaceFlowStore originalStore{};
    originalStore.maximumCachedActiveTiles = 18U;
    if (!selectOrAcquirePersistentSurfaceFlowTile(originalStore, world, siteA, 0.0, false, &workQueue) ||
        !stepStoreSubsteps(originalStore, initialClock, 20, 0.05, workQueue) ||
        !selectOrAcquirePersistentSurfaceFlowTile(originalStore, world,
                                                  glm::normalize(siteA + eastAxis * (450.0 / radiusMeters)),
                                                  originalStore.sessionElapsedSeconds, false, &workQueue) ||
        !selectOrAcquirePersistentSurfaceFlowTile(originalStore, world,
                                                  glm::normalize(siteA + eastAxis * (900.0 / radiusMeters)),
                                                  originalStore.sessionElapsedSeconds, false, &workQueue)) {
        return false;
    }

    auto encoded = encodePersistentSurfaceFlowStore(originalStore, world);
    if (!encoded || encoded->empty()) {
        return false;
    }
    auto decoded = decodePersistentSurfaceFlowStore(*encoded, world, &workQueue);
    if (!decoded) {
        std::fprintf(stderr, "[coupled-domain-test] decodePersistentSurfaceFlowStore failed: %s\n",
                     decoded.error().c_str());
        return false;
    }

    bool codecExactMatch =
        decoded->sourceRunIdentity == originalStore.sourceRunIdentity &&
        decoded->sourceMatterRevision == originalStore.sourceMatterRevision &&
        decoded->completedCanonicalSubsteps == originalStore.completedCanonicalSubsteps &&
        decoded->activeTileKey == originalStore.activeTileKey && decoded->tiles.size() == originalStore.tiles.size() &&
        decoded->archivedTiles.size() == originalStore.archivedTiles.size() &&
        decoded->seamEdgeDischargesSquareMetersPerSecond == originalStore.seamEdgeDischargesSquareMetersPerSecond &&
        decoded->seamFluxHistories.size() == originalStore.seamFluxHistories.size();

    for (const auto& [tileKey, entry] : originalStore.tiles) {
        const auto decodedIterator = decoded->tiles.find(tileKey);
        codecExactMatch &= (decodedIterator != decoded->tiles.end()) &&
                           compareTilesBitwise(entry.patch, decodedIterator->second.patch);
    }

    // Advance BOTH original and decoded stores by 20 more steps (1.0 s) and confirm bitwise continuation!
    if (!stepStoreSubsteps(originalStore, initialClock, 20, 0.05, workQueue) ||
        !stepStoreSubsteps(*decoded, initialClock, 20, 0.05, workQueue)) {
        return false;
    }
    const bool continuationBitwise = compareTilesBitwise(*activePersistentSurfaceFlowTile(originalStore),
                                                         *activePersistentSurfaceFlowTile(*decoded));

    // Corrupt / truncated / bit-flipped payloads must fail gracefully.
    std::vector<std::byte> truncatedBytes(encoded->begin(), encoded->begin() + 32);
    std::vector<std::byte> badMagicBytes = *encoded;
    badMagicBytes[0] = std::byte{0x00};
    std::vector<std::byte> bodyBitFlipBytes = *encoded;
    bodyBitFlipBytes[bodyBitFlipBytes.size() / 2U] ^= std::byte{0x01};
    const bool rejectsCorrupt = !decodePersistentSurfaceFlowStore(truncatedBytes, world, &workQueue).has_value() &&
                                !decodePersistentSurfaceFlowStore(badMagicBytes, world, &workQueue).has_value() &&
                                !decodePersistentSurfaceFlowStore(bodyBitFlipBytes, world, &workQueue).has_value();

    // Bounded cold archive memory guard: cap cold archive to 18 tiles (2 domains) and traverse 6 domains.
    PersistentSurfaceFlowStore boundedColdStore{};
    boundedColdStore.maximumCachedActiveTiles = 9U;
    boundedColdStore.maximumArchivedTiles = 18U;
    for (int domainIndex = 0; domainIndex < 6; ++domainIndex) {
        const glm::dvec3 domainDirection =
            glm::normalize(siteA + eastAxis * ((450.0 * static_cast<double>(domainIndex)) / radiusMeters));
        if (!selectOrAcquirePersistentSurfaceFlowTile(boundedColdStore, world, domainDirection, 0.0, false,
                                                      &workQueue)) {
            return false;
        }
    }
    const bool coldBudgetEnforced = boundedColdStore.tiles.size() == 9U &&
                                    boundedColdStore.archivedTiles.size() == 18U &&
                                    boundedColdStore.evictedArchivedTileCount == 27U;

    std::printf("  [4R3-binary-codec] bytes=%zu hot=%zu cold=%zu seams=%zu exact=%d contBitwise=%d corruptRejected=%d "
                "| coldCap=%zu/%zu pruned=%llu\n",
                encoded->size(), decoded->tiles.size(), decoded->archivedTiles.size(),
                decoded->seamEdgeDischargesSquareMetersPerSecond.size(), codecExactMatch ? 1 : 0,
                continuationBitwise ? 1 : 0, rejectsCorrupt ? 1 : 0, boundedColdStore.archivedTiles.size(),
                boundedColdStore.maximumArchivedTiles,
                static_cast<unsigned long long>(boundedColdStore.evictedArchivedTileCount));
    return codecExactMatch && continuationBitwise && rejectsCorrupt && coldBudgetEnforced;
}

bool checkLargeSidecarDiskRoundTripAndCrossSeedRejection(const planetRun::Snapshot& seedFortyTwoWorld,
                                                         core::WorkQueue& workQueue) {
    const double radiusMeters = seedFortyTwoWorld.reference.meanSurfaceRadiusMeters;
    const auto initialClock = seedFortyTwoWorld.sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 siteA{1.0, 0.0, 0.0};
    const WorldSurfaceFlowTileKey keyA = quantizeWorldSurfaceFlowTileKey(
        seedFortyTwoWorld.runIdentity, seedFortyTwoWorld.sample->matter->fields->revision, siteA, radiusMeters);
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalWorldTileTangentFrame(keyA, siteA, eastAxis, southAxis);

    // 1. Reproduce P1 #3 audit: visit 24 distinct tile groups (~216 tiles, > 67 MiB uncompressed) and round-trip on
    //    real disk with atomic write/read using the unified byte budget.
    PersistentSurfaceFlowStore largeStore{};
    for (int groupIndex = 0; groupIndex < 24; ++groupIndex) {
        const glm::dvec3 groupDirection =
            glm::normalize(siteA + eastAxis * ((450.0 * static_cast<double>(groupIndex)) / radiusMeters));
        if (!selectOrAcquirePersistentSurfaceFlowTile(largeStore, seedFortyTwoWorld, groupDirection,
                                                      largeStore.sessionElapsedSeconds, false, &workQueue)) {
            return false;
        }
    }
    if (!stepStoreSubsteps(largeStore, initialClock, 10, 0.05, workQueue)) {
        return false;
    }
    auto largeEncoded =
        encodePersistentSurfaceFlowStore(largeStore, seedFortyTwoWorld, persistentSurfaceFlowMaximumArchiveBytes);
    if (!largeEncoded) {
        std::fprintf(stderr, "[coupled-domain-test] 24-group encode failed: %s\n", largeEncoded.error().c_str());
        return false;
    }
    const bool exceededLegacySixtyFourMiB = largeEncoded->size() > (64U * 1024U * 1024U);
    const bool withinUnifiedBudget = largeEncoded->size() <= persistentSurfaceFlowMaximumArchiveBytes;

    const std::filesystem::path temporarySidecarPath =
        std::filesystem::temp_directory_path() / "derivean-4g3a-p1-3-test.sflow";
    std::error_code cleanupError;
    std::filesystem::remove(temporarySidecarPath, cleanupError);
    const auto diskWritten = planetFile::writePlanetFileAtomically(temporarySidecarPath, *largeEncoded);
    const auto diskRead = planetFile::readPlanetFile(temporarySidecarPath, persistentSurfaceFlowMaximumArchiveBytes);
    std::filesystem::remove(temporarySidecarPath, cleanupError);
    if (!diskWritten || !diskRead || *diskRead != *largeEncoded) {
        std::fprintf(stderr, "[coupled-domain-test] 24-group disk write/read mismatch!\n");
        return false;
    }
    auto largeDecoded = decodePersistentSurfaceFlowStore(*diskRead, seedFortyTwoWorld, &workQueue, true,
                                                         persistentSurfaceFlowMaximumArchiveBytes);
    if (!largeDecoded) {
        std::fprintf(stderr, "[coupled-domain-test] 24-group disk decode failed: %s\n", largeDecoded.error().c_str());
        return false;
    }
    bool largeExactMatch = largeDecoded->tiles.size() == largeStore.tiles.size() &&
                           largeDecoded->archivedTiles.size() == largeStore.archivedTiles.size();
    for (const auto& [tileKey, entry] : largeStore.tiles) {
        const auto iterator = largeDecoded->tiles.find(tileKey);
        largeExactMatch &=
            (iterator != largeDecoded->tiles.end()) && compareTilesBitwise(entry.patch, iterator->second.patch);
    }
    if (!stepStoreSubsteps(largeStore, initialClock, 10, 0.05, workQueue) ||
        !stepStoreSubsteps(*largeDecoded, initialClock, 10, 0.05, workQueue)) {
        return false;
    }
    const bool largePostReloadContinuation = compareTilesBitwise(*activePersistentSurfaceFlowTile(largeStore),
                                                                 *activePersistentSurfaceFlowTile(*largeDecoded));

    // 2. Unified write/read byte budget pruning: encode with 16 MiB cap prunes oldest cold tiles cleanly and reloads;
    //    impossibly small 1 KiB cap returns explicit error instead of writing an unreadable oversized file.
    constexpr std::size_t sixteenMiB = 16U * 1024U * 1024U;
    auto prunedEncoded = encodePersistentSurfaceFlowStore(largeStore, seedFortyTwoWorld, sixteenMiB);
    const auto prunedDecoded = prunedEncoded ? decodePersistentSurfaceFlowStore(*prunedEncoded, seedFortyTwoWorld,
                                                                                &workQueue, true, sixteenMiB)
                                             : std::unexpected(std::string("encode failed"));
    const bool budgetPrunedCleanly = prunedEncoded.has_value() && prunedEncoded->size() <= sixteenMiB &&
                                     prunedDecoded.has_value() &&
                                     prunedDecoded->tiles.size() == largeStore.tiles.size() &&
                                     prunedDecoded->archivedTiles.size() < largeStore.archivedTiles.size();
    const bool tinyBudgetRejected = !encodePersistentSurfaceFlowStore(largeStore, seedFortyTwoWorld, 1024U).has_value();

    // 3. Cryptographic save binding: Seed-42 .sflow MUST be rejected on Seed-43 planet (same revision == 1,
    //    allowRunIdentityRebind == true), and paired .drvplanet archive must preserve sidecar SHA-256 digest.
    planetRun::Configuration seedFortyThreeConfiguration{};
    seedFortyThreeConfiguration.seed = 43U;
    const auto seedFortyThreeResult =
        planetRun::PlanetModel::initialize(seedFortyThreeConfiguration, 2U, std::stop_token{}, workQueue);
    if (!seedFortyThreeResult || !*seedFortyThreeResult) {
        return false;
    }
    const auto crossSeedDecode = decodePersistentSurfaceFlowStore(*largeEncoded, **seedFortyThreeResult, &workQueue,
                                                                  true, persistentSurfaceFlowMaximumArchiveBytes);
    const bool crossSeedRejected = !crossSeedDecode.has_value();

    const planetArchive::Sha256Digest sidecarDigest = planetArchive::computeSha256Digest(*largeEncoded);
    auto snapshotWithDigest = std::make_shared<planetRun::Snapshot>(seedFortyTwoWorld);
    snapshotWithDigest->expectedSurfaceFlowSidecarDigestSha256 = sidecarDigest;
    const planetRun::Status statusWithDigest{
        seedFortyTwoWorld.runIdentity, planetRun::Configuration{}, 0U, planetRun::Phase::paused, {},
        std::move(snapshotWithDigest),
    };
    const auto encodedPlanet = planetRestoration::encode(statusWithDigest);
    const auto decodedPlanet = encodedPlanet ? planetRestoration::decode(*encodedPlanet, 99U, 2U)
                                             : std::unexpected(std::string("encode fail"));
    const bool pairedDigestPreserved = decodedPlanet.has_value() && decodedPlanet->snapshot &&
                                       decodedPlanet->snapshot->planetSeed == seedFortyTwoWorld.planetSeed &&
                                       decodedPlanet->snapshot->expectedSurfaceFlowSidecarDigestSha256 == sidecarDigest;

    std::printf("  [4G3a-P1-3-sflow] 24-group bytes=%.2f MiB (>64MiB=%d <=128MiB=%d) hot=%zu cold=%zu exact=%d "
                "postReloadBitwise=%d | 16MiBPrune=%d tinyRejected=%d | seed42On43Rejected=%d pairedDigest=%d\n",
                static_cast<double>(largeEncoded->size()) / (1024.0 * 1024.0), exceededLegacySixtyFourMiB ? 1 : 0,
                withinUnifiedBudget ? 1 : 0, largeDecoded->tiles.size(), largeDecoded->archivedTiles.size(),
                largeExactMatch ? 1 : 0, largePostReloadContinuation ? 1 : 0, budgetPrunedCleanly ? 1 : 0,
                tinyBudgetRejected ? 1 : 0, crossSeedRejected ? 1 : 0, pairedDigestPreserved ? 1 : 0);

    return exceededLegacySixtyFourMiB && withinUnifiedBudget && largeExactMatch && largePostReloadContinuation &&
           budgetPrunedCleanly && tinyBudgetRejected && crossSeedRejected && pairedDigestPreserved;
}

} // namespace

bool checkCoupledFluidDomainsAndPersistence() {
    core::WorkQueue workQueue(4U);
    const auto worldResult =
        planetRun::PlanetModel::initialize(planetRun::Configuration{}, 1U, std::stop_token{}, workQueue);
    if (!worldResult || !*worldResult) {
        std::fprintf(stderr, "[coupled-domain-test] PlanetModel::initialize failed.\n");
        return false;
    }
    const auto& world = **worldResult;
    return checkFourFAuditOneCubicMeterPulseAndExactSeamConservation(world, workQueue) &&
           checkRotatedCubeFaceSeamPulseConservationAndCameraInvariance(world, workQueue) &&
           checkPausedPublishedNeighborhoodOverlayStability(world, workQueue) &&
           checkDeferredSeamFluxHistoryExactOppositeSignReplay(world, workQueue) &&
           checkBinaryPersistenceCodecRoundTripAndColdArchiveBudget(world, workQueue) &&
           checkLargeSidecarDiskRoundTripAndCrossSeedRejection(world, workQueue) &&
           checkSurfaceFlowCoherenceAndInterGroupTransmission(*worldResult);
}

} // namespace derivean::engine::test
