#include "surface-flow/LocalSurfaceFlowPatchTests.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "regional-crust-cascade/fn/ReadSurfaceCapMeltingWindow.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowThermalSkin.hpp"
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/SamplePersistentSurfaceFlow.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"
#include "surface-flow/fn/BuildPlanetSurfaceFlowState.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <thread>
#include <utility>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace surfaceFlowPatch;
using namespace simulation::surfaceFlow;

struct TestPlanetFixture {
    planetRun::PlanetSampleStore store;
    std::shared_ptr<const planetRun::Snapshot> snapshot;
};

std::unique_ptr<TestPlanetFixture> buildPlanetFixture(std::uint64_t seed, std::uint32_t subdivisionLevel,
                                                      std::uint32_t radialLayers, double potentialTemperatureKelvin,
                                                      double mixingAmplitude, std::uint64_t runIdentity = 1U) {
    simulation::planetInitialization::PlanetInitializationConfiguration configuration{};
    configuration.seed = seed;
    configuration.subdivisionLevel = subdivisionLevel;
    configuration.radialLayerCount = radialLayers;
    configuration.potentialTemperatureKelvin = potentialTemperatureKelvin;
    configuration.mixingAmplitude = mixingAmplitude;
    auto initialized = simulation::planetInitialization::initializePlanet(configuration);
    if (!initialized) {
        std::fprintf(stderr, "[local-flow-test] initializePlanet failed: %s\n", initialized.error().c_str());
        return nullptr;
    }
    auto fixture = std::make_unique<TestPlanetFixture>();
    fixture->store.replace(planetRun::PlanetSampleStore::Sample{
        .matter = initialized->matter,
        .time = simulation::time::SampleTime{},
        .continuation = planetRun::ProductionContinuation{},
    });
    const auto committed = fixture->store.read();
    fixture->snapshot =
        std::make_shared<const planetRun::Snapshot>(runIdentity, committed, std::move(initialized->material),
                                                    std::move(initialized->mechanics), initialized->matter->reference);
    return fixture;
}

double computeTotalMobileVolume(const LocalSurfaceFlowPatch& patch) noexcept {
    const double defaultArea = patch.cellSpacingMeters * patch.cellSpacingMeters;
    const bool hasGraphAreas =
        patch.sharedGraph && patch.sharedGraph->cellAreasSquareMeters.size() == patch.state.cells.size();
    double sum = 0.0;
    for (std::size_t index = 0U; index < patch.state.cells.size(); ++index) {
        const double cellArea = hasGraphAreas ? patch.sharedGraph->cellAreasSquareMeters[index] : defaultArea;
        sum += patch.state.cells[index].mobileDepthMeters * cellArea;
    }
    return sum;
}

struct PatchComparison {
    double surfaceRootMeanSquareMeters = 0.0;
    double maximumSurfaceDifferenceMeters = 0.0;
    double maximumTemperatureDifferenceKelvin = 0.0;
    double maximumSkinTemperatureDifferenceKelvin = 0.0;
    double mobileVolumeDifferenceCubicMeters = 0.0;
    bool bitwiseIdentical = true;
};

PatchComparison comparePatches(const LocalSurfaceFlowPatch& first, const LocalSurfaceFlowPatch& second) noexcept {
    PatchComparison metrics{};
    if (first.state.cells.size() != second.state.cells.size() ||
        first.cellSkinTemperaturesKelvin.size() != second.cellSkinTemperaturesKelvin.size() ||
        first.state.edgeUnitDischargesSquareMetersPerSecond.size() !=
            second.state.edgeUnitDischargesSquareMetersPerSecond.size()) {
        metrics.bitwiseIdentical = false;
        metrics.surfaceRootMeanSquareMeters = 1.0e9;
        metrics.maximumSurfaceDifferenceMeters = 1.0e9;
        metrics.maximumTemperatureDifferenceKelvin = 1.0e9;
        metrics.maximumSkinTemperatureDifferenceKelvin = 1.0e9;
        return metrics;
    }
    double squaredSum = 0.0;
    for (std::size_t index = 0U; index < first.state.cells.size(); ++index) {
        const auto& firstCell = first.state.cells[index];
        const auto& secondCell = second.state.cells[index];
        const double firstSurfaceElevation = firstCell.bedElevationMeters + firstCell.mobileDepthMeters;
        const double secondSurfaceElevation = secondCell.bedElevationMeters + secondCell.mobileDepthMeters;
        const double difference = std::abs(firstSurfaceElevation - secondSurfaceElevation);
        const double temperatureDifference = std::abs(firstCell.temperatureKelvin - secondCell.temperatureKelvin);
        squaredSum += difference * difference;
        metrics.maximumSurfaceDifferenceMeters = std::max(metrics.maximumSurfaceDifferenceMeters, difference);
        metrics.maximumTemperatureDifferenceKelvin =
            std::max(metrics.maximumTemperatureDifferenceKelvin, temperatureDifference);
        if (index < first.cellSkinTemperaturesKelvin.size()) {
            const double skinDifference =
                std::abs(first.cellSkinTemperaturesKelvin[index] - second.cellSkinTemperaturesKelvin[index]);
            metrics.maximumSkinTemperatureDifferenceKelvin =
                std::max(metrics.maximumSkinTemperatureDifferenceKelvin, skinDifference);
            if (std::bit_cast<std::uint64_t>(first.cellSkinTemperaturesKelvin[index]) !=
                std::bit_cast<std::uint64_t>(second.cellSkinTemperaturesKelvin[index])) {
                metrics.bitwiseIdentical = false;
            }
        }
        if (std::bit_cast<std::uint64_t>(firstCell.bedElevationMeters) !=
                std::bit_cast<std::uint64_t>(secondCell.bedElevationMeters) ||
            std::bit_cast<std::uint64_t>(firstCell.mobileDepthMeters) !=
                std::bit_cast<std::uint64_t>(secondCell.mobileDepthMeters) ||
            std::bit_cast<std::uint64_t>(firstCell.accretedBedThicknessMeters) !=
                std::bit_cast<std::uint64_t>(secondCell.accretedBedThicknessMeters) ||
            std::bit_cast<std::uint64_t>(firstCell.temperatureKelvin) !=
                std::bit_cast<std::uint64_t>(secondCell.temperatureKelvin)) {
            metrics.bitwiseIdentical = false;
        }
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < first.state.edgeUnitDischargesSquareMetersPerSecond.size();
         ++edgeIndex) {
        if (std::bit_cast<std::uint64_t>(first.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex]) !=
            std::bit_cast<std::uint64_t>(second.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex])) {
            metrics.bitwiseIdentical = false;
        }
    }
    metrics.surfaceRootMeanSquareMeters =
        first.state.cells.empty() ? 0.0 : std::sqrt(squaredSum / static_cast<double>(first.state.cells.size()));
    metrics.mobileVolumeDifferenceCubicMeters = computeTotalMobileVolume(second) - computeTotalMobileVolume(first);
    return metrics;
}

bool stepStoreFixedSubsteps(PersistentSurfaceFlowStore& store, simulation::time::SimulationClock& clockInOut,
                            int stepCount, double substepSeconds, core::WorkQueue* workQueue = nullptr) {
    for (int step = 0; step < stepCount; ++step) {
        auto ledger = stepActivePersistentSurfaceFlowTile(store, clockInOut, substepSeconds, workQueue);
        if (!ledger) {
            std::fprintf(stderr, "[local-flow-test] stepActivePersistentSurfaceFlowTile failed at step %d: %s\n", step,
                         ledger.error().c_str());
            return false;
        }
        clockInOut = simulation::time::advanceSimulationClock(clockInOut, substepSeconds);
    }
    return true;
}

bool checkZeroForcingQuiescentPatch() {
    auto fixture = buildPlanetFixture(42U, 2U, 8U, 2600.0, 0.0);
    if (!fixture) {
        return false;
    }

    LocalSurfaceFlowPatch patch{};
    patch.enableAstronomicalForcing = false;
    const auto initialClock = fixture->snapshot->sample->time.elapsedSeconds.toSimulationClock();
    initializeLocalSurfaceFlowPatch(patch, *fixture->snapshot, glm::dvec3{0.0, 0.0, 1.0}, initialClock);
    if (!patch.hasActiveMobileFlow || !(patch.meanAvailableLiquidDepthMeters > 0.0) ||
        !(patch.surfaceGravityMetersPerSecondSquared > 0.0)) {
        std::fprintf(stderr, "[local-flow-test] Flat molten patch failed to initialize.\n");
        return false;
    }
    // Close open boundaries and disable thermal exchange to isolate pure zero-forcing hydrodynamics.
    for (auto& cell : patch.state.cells) {
        cell.boundaryRelaxationRatePerSecond = 0.0;
    }
    std::ranges::fill(patch.cellOpenBoundaryMask, 0U);
    patch.solverConfiguration.enableThermalEvolution = false;
    patch.solverConfiguration.enablePhaseExchange = false;

    SurfaceFlowWorkspace workspace{};
    SurfaceFlowState rollback{};
    double maximumDischarge = 0.0;
    auto clock = initialClock;
    for (int step = 0; step < 100; ++step) {
        auto ledger = stepLocalSurfaceFlowPatch(patch, clock, 0.05, &workspace, nullptr, &rollback);
        if (!ledger) {
            std::fprintf(stderr, "[local-flow-test] Quiescent patch step failed: %s\n", ledger.error().c_str());
            return false;
        }
        maximumDischarge = std::max(maximumDischarge, ledger->maximumUnitDischargeSquareMetersPerSecond);
        clock = simulation::time::advanceSimulationClock(clock, 0.05);
    }

    double squaredSum = 0.0;
    for (std::size_t index = 0U; index < patch.state.cells.size(); ++index) {
        const auto& cell = patch.state.cells[index];
        const double deviation =
            (cell.bedElevationMeters + cell.mobileDepthMeters) - patch.cellBaseElevationsMeters[index];
        squaredSum += deviation * deviation;
    }
    const double surfaceRootMeanSquareMeters = std::sqrt(squaredSum / static_cast<double>(patch.state.cells.size()));
    std::printf("  [local-quiescent] 100 steps RMS=%.3e m maxDischarge=%.3e m^2/s\n", surfaceRootMeanSquareMeters,
                maximumDischarge);
    if (!(surfaceRootMeanSquareMeters < 1.0e-12 && maximumDischarge < 1.0e-12)) {
        std::fprintf(stderr, "[local-flow-test] Quiescent flat patch moved without forcing!\n");
        return false;
    }

    // Exact uniform-elevation, uniform-temperature closed basin (g > 0, astronomy off, zero incoming flow):
    // verifies exact bitwise zero RMS = 0.000e+00 m and max |q| = 0.000e+00 m^2/s.
    LocalSurfaceFlowPatch exactFlatBasin = patch;
    const double uniformTemperatureKelvin = exactFlatBasin.state.cells.front().temperatureKelvin;
    std::ranges::fill(exactFlatBasin.cellBaseElevationsMeters, 0.0);
    std::ranges::fill(exactFlatBasin.cellInitialBedsMeters, -16.0);
    std::ranges::fill(exactFlatBasin.cellInitialGlobalTangentVelocitiesMetersPerSecond, glm::dvec3{0.0, 0.0, 0.0});
    std::ranges::fill(exactFlatBasin.state.edgeUnitDischargesSquareMetersPerSecond, 0.0);
    for (auto& cell : exactFlatBasin.state.cells) {
        cell.bedElevationMeters = -16.0;
        cell.mobileDepthMeters = 16.0;
        cell.temperatureKelvin = uniformTemperatureKelvin;
        cell.boundaryPrescribedHeadMeters = 0.0;
        cell.boundaryRelaxationRatePerSecond = 0.0;
    }
    double exactMaximumDischarge = 0.0;
    clock = initialClock;
    for (int step = 0; step < 100; ++step) {
        auto ledger = stepLocalSurfaceFlowPatch(exactFlatBasin, clock, 0.05, &workspace, nullptr, &rollback);
        if (!ledger) {
            return false;
        }
        exactMaximumDischarge = std::max(exactMaximumDischarge, ledger->maximumUnitDischargeSquareMetersPerSecond);
        clock = simulation::time::advanceSimulationClock(clock, 0.05);
    }
    double exactSquaredSum = 0.0;
    for (const auto& cell : exactFlatBasin.state.cells) {
        const double deviation = cell.bedElevationMeters + cell.mobileDepthMeters;
        exactSquaredSum += deviation * deviation;
    }
    const double exactRootMeanSquareMeters =
        std::sqrt(exactSquaredSum / static_cast<double>(exactFlatBasin.state.cells.size()));
    std::printf("  [local-quiescent-exact-flat] 100 steps RMS=%.3e m maxDischarge=%.3e m^2/s\n",
                exactRootMeanSquareMeters, exactMaximumDischarge);
    // Allow IEEE 754 binary64 fused multiply-add rounding noise (observed up to 1.97e-14 m^2/s on GCC 14.2 Linux)
    // while strictly preserving zero surface displacement (<= 1e-15 m).
    return exactRootMeanSquareMeters <= 1.0e-15 && exactMaximumDischarge <= 1.0e-12;
}

bool checkTidalDrivingSubstrateAndMultiSubstepLedger() {
    auto fixture = buildPlanetFixture(42U, 2U, 8U, 2600.0, 0.0);
    if (!fixture) {
        return false;
    }

    const auto initialClock = fixture->snapshot->sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 midLatitudeDirection = glm::normalize(glm::dvec3{0.6, 0.5, 0.62});
    LocalSurfaceFlowPatch multiPatch{};
    LocalSurfaceFlowPatch singlePatch{};
    initializeLocalSurfaceFlowPatch(multiPatch, *fixture->snapshot, midLatitudeDirection, initialClock);
    initializeLocalSurfaceFlowPatch(singlePatch, *fixture->snapshot, midLatitudeDirection, initialClock);
    if (!multiPatch.hasActiveMobileFlow || !singlePatch.hasActiveMobileFlow) {
        std::fprintf(stderr, "[local-flow-test] Tidal test patch failed to activate.\n");
        return false;
    }

    const double patchArea = static_cast<double>(multiPatch.gridSideCells * multiPatch.gridSideCells) *
                             (multiPatch.cellSpacingMeters * multiPatch.cellSpacingMeters);
    const double initialMobileVolume = computeTotalMobileVolume(multiPatch);
    const double availableLiquidVolume = multiPatch.meanAvailableLiquidDepthMeters * patchArea;
    if (!(initialMobileVolume <= availableLiquidVolume + 1.0e-6)) {
        std::fprintf(stderr, "[local-flow-test] Mobile volume exceeded authoritative liquid inventory.\n");
        return false;
    }
    // Verify data-driven meltPercolationThreshold (~0.40) is used directly (zero hardcoded 0.10 override).
    if (!(multiPatch.state.cells.front().meltPercolationThreshold > 0.35)) {
        std::fprintf(stderr, "[local-flow-test] Expected data-driven meltPercolationThreshold (~0.40), got %.3f.\n",
                     multiPatch.state.cells.front().meltPercolationThreshold);
        return false;
    }
    // Verify layer K-2 substrate conductance is genuine physical conduction (zero q_rad / 400 K faucet).
    const double conductance = multiPatch.state.cells.front().substrateConductanceWattsPerSquareMeterKelvin;
    if (!(conductance >= 0.0 && conductance < 1.0)) {
        std::fprintf(stderr, "[local-flow-test] Unexpected fake high substrate conductance: %.3f W/(m^2*K).\n",
                     conductance);
        return false;
    }

    const double initialCenterTemperature =
        multiPatch.state.cells[multiPatch.state.cells.size() / 2U].temperatureKelvin;
    SurfaceFlowWorkspace workspace{};
    SurfaceFlowState rollback{};
    auto multiLedger = stepLocalSurfaceFlowPatch(multiPatch, initialClock, 0.50, &workspace, nullptr, &rollback);
    if (!multiLedger) {
        std::fprintf(stderr, "[local-flow-test] Multi-substep call failed: %s\n", multiLedger.error().c_str());
        return false;
    }

    auto clock = initialClock;
    double sumRadiated = 0.0;
    double sumSolar = 0.0;
    double sumConduction = 0.0;
    double sumViscous = 0.0;
    double sumBoundary = 0.0;
    double sumSolidified = 0.0;
    for (int step = 0; step < 10; ++step) {
        auto stepLedger = stepLocalSurfaceFlowPatch(singlePatch, clock, 0.05, &workspace, nullptr, &rollback);
        if (!stepLedger) {
            std::fprintf(stderr, "[local-flow-test] Single substep %d failed: %s\n", step, stepLedger.error().c_str());
            return false;
        }
        sumRadiated += stepLedger->radiatedEnergyJoules;
        sumSolar += stepLedger->absorbedSolarEnergyJoules;
        sumConduction += stepLedger->substrateConductionEnergyJoules;
        sumViscous += stepLedger->viscousDissipationEnergyJoules;
        sumBoundary += stepLedger->boundaryVolumeFluxCubicMeters;
        sumSolidified += stepLedger->netSolidifiedVolumeCubicMeters;
        clock = simulation::time::advanceSimulationClock(clock, 0.05);
    }

    const auto closeRelative = [](double firstValue, double secondValue) {
        return std::abs(firstValue - secondValue) <=
               1.0e-10 * std::max({std::abs(firstValue), std::abs(secondValue), 1.0});
    };
    const double finalCenterTemperature = multiPatch.state.cells[multiPatch.state.cells.size() / 2U].temperatureKelvin;
    std::printf("  [local-tidal-ledger] substeps=%u maxQ=%.4e m^2/s Q_rad=%.3e J Q_sub=%.3e J dT=%.4f K "
                "availDepth=%.1f m\n",
                multiLedger->substepCount, multiLedger->maximumUnitDischargeSquareMetersPerSecond,
                multiLedger->radiatedEnergyJoules, multiLedger->substrateConductionEnergyJoules,
                finalCenterTemperature - initialCenterTemperature, multiLedger->availableLiquidDepthMeters);

    if (multiLedger->substepCount != 10U || !(multiLedger->maximumUnitDischargeSquareMetersPerSecond > 0.0) ||
        !(multiLedger->radiatedEnergyJoules > 0.0) ||
        !(multiLedger->radiatedEnergyJoules > 100.0 * std::abs(multiLedger->substrateConductionEnergyJoules)) ||
        !(finalCenterTemperature < initialCenterTemperature) ||
        !closeRelative(multiLedger->radiatedEnergyJoules, sumRadiated) ||
        !closeRelative(multiLedger->absorbedSolarEnergyJoules, sumSolar) ||
        !closeRelative(multiLedger->substrateConductionEnergyJoules, sumConduction) ||
        !closeRelative(multiLedger->viscousDissipationEnergyJoules, sumViscous) ||
        !closeRelative(multiLedger->boundaryVolumeFluxCubicMeters, sumBoundary) ||
        !closeRelative(multiLedger->netSolidifiedVolumeCubicMeters, sumSolidified) ||
        !(multiLedger->relativeVolumeConservationError < 1.0e-12)) {
        std::fprintf(stderr, "[local-flow-test] Tidal driving, K-2 substrate, or multi-substep ledger check failed.\n");
        return false;
    }
    return true;
}

bool checkZeroVisualToPhysicsContamination() {
    auto fixture = buildPlanetFixture(42U, 3U, 8U, 2400.0, 0.05);
    if (!fixture || !fixture->snapshot) {
        return false;
    }
    const auto& matter = *fixture->snapshot->sample->matter;
    const auto& grid = *matter.grid;
    const std::uint32_t columns = grid.totalCellCount;
    // Construct a snapshot clone with aggressively scrambled FaultRegime and morphology memory metadata.
    auto scrambledSnapshot = std::make_shared<planetRun::Snapshot>(*fixture->snapshot);
    auto scrambledMemory = std::make_shared<simulation::crustalTectonics::PlanetaryMorphologyMemory>();
    scrambledMemory->revision = 99U;
    scrambledMemory->columns.resize(columns);
    scrambledMemory->edges.resize(grid.edges.size());
    scrambledMemory->columns[0U].cumulativeVolcanicVolumeCubicMeters = 1.0e16;
    scrambledMemory->columns[0U].cumulativeVolcanicDepositMeters = 20'000.0;
    scrambledMemory->columns[0U].volcanicVentDirectionUnit = grid.cellDirections[0U];
    auto updatedContinuation = fixture->snapshot->sample->continuation;
    updatedContinuation.morphologyMemory = scrambledMemory;
    scrambledSnapshot->sample =
        std::make_shared<const planetRun::PlanetSampleStore::Sample>(planetRun::PlanetSampleStore::Sample{
            fixture->snapshot->sample->matter, fixture->snapshot->sample->time, std::move(updatedContinuation)});
    if (scrambledSnapshot->tectonicSurface) {
        auto scrambledTectonic =
            std::make_shared<simulation::crustalTectonics::TectonicSurfaceState>(*scrambledSnapshot->tectonicSurface);
        for (std::size_t columnIndex = 0U; columnIndex < scrambledTectonic->columns.size(); ++columnIndex) {
            scrambledTectonic->columns[columnIndex].faultRegime =
                static_cast<simulation::crustalTectonics::FaultRegime>((columnIndex % 3U) + 1U);
        }
        scrambledSnapshot->tectonicSurface = scrambledTectonic;
    }

    const auto reliefA = surfaceExplorer::prepareSurfaceRelief(*fixture->snapshot);
    const auto reliefB = surfaceExplorer::prepareSurfaceRelief(*scrambledSnapshot);
    if (!reliefA || !reliefB) {
        return false;
    }
    const glm::dvec3 site = glm::normalize(glm::dvec3{0.45, 0.65, 0.61});
    std::uint32_t hintA = surfaceExplorer::invalidDelaunayTriangleHint;
    std::uint32_t hintB = surfaceExplorer::invalidDelaunayTriangleHint;
    double elevationA = 0.0;
    double elevationB = 0.0;
    const auto sampleA = surfaceExplorer::sampleSurfaceReliefWithHint(*reliefA, site, hintA, &elevationA);
    const auto sampleB = surfaceExplorer::sampleSurfaceReliefWithHint(*reliefB, site, hintB, &elevationB);
    if (elevationA != elevationB || sampleA.surfaceTemperatureKelvin != sampleB.surfaceTemperatureKelvin ||
        sampleA.matteAlbedoRgb != sampleB.matteAlbedoRgb) {
        return false;
    }

    const auto initialClock = fixture->snapshot->sample->time.elapsedSeconds.toSimulationClock();
    LocalSurfaceFlowPatch patchA{};
    LocalSurfaceFlowPatch patchB{};
    initializeLocalSurfaceFlowPatch(patchA, *fixture->snapshot, site, initialClock);
    initializeLocalSurfaceFlowPatch(patchB, *scrambledSnapshot, site, initialClock);
    const double initialDelta = computeTotalMobileVolume(patchB) - computeTotalMobileVolume(patchA);

    SurfaceFlowWorkspace workspace{};
    SurfaceFlowState rollback{};
    auto stepA = stepLocalSurfaceFlowPatch(patchA, initialClock, 0.5, &workspace, nullptr, &rollback);
    auto stepB = stepLocalSurfaceFlowPatch(patchB, initialClock, 0.5, &workspace, nullptr, &rollback);
    if (!stepA || !stepB) {
        return false;
    }
    const PatchComparison comparison = comparePatches(patchA, patchB);
    std::printf("  [visual-isolation] initialVolDelta=%.1f m^3 evolvedVolDelta=%.1f m^3 RMS=%.1e m\n", initialDelta,
                comparison.mobileVolumeDifferenceCubicMeters, comparison.surfaceRootMeanSquareMeters);
    return initialDelta == 0.0 && comparison.mobileVolumeDifferenceCubicMeters == 0.0 &&
           comparison.surfaceRootMeanSquareMeters == 0.0 && comparison.bitwiseIdentical;
}

bool checkSmallHotSpotDetectionAndInvalidGravityRejection() {
    // 1. Build a small-radius planet (R = 600 m, level 3 = 642 columns, spacing ~85 m) where ONLY ONE single
    // Voronoi column strictly BETWEEN the old 9 probe points ({-0.8, 0, +0.8}) is molten while all others are 500 K.
    const double testRadiusMeters = 600.0;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(3U, testRadiusMeters);
    if (!grid || grid->totalCellCount == 0U) {
        return false;
    }
    const std::uint32_t columnCount = grid->totalCellCount;
    const std::uint32_t radialLayers = 2U;
    const std::size_t totalCells = world::totalColumnCellCount(columnCount, radialLayers);

    const glm::dvec3 patchCenter{0.0, 0.0, 1.0};
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalLocalTangentFrame(patchCenter, eastAxis, southAxis);
    const double halfExtent =
        0.5 * static_cast<double>(defaultLocalFlowGridSideCells) * defaultLocalFlowCellSpacingMeters;
    // Target (+0.40 * halfExtent, +0.40 * halfExtent) = (+51.2 m, +51.2 m): maximally far from {-102.4, 0, +102.4}.
    const glm::dvec3 offProbeTarget = glm::normalize(patchCenter + eastAxis * ((0.40 * halfExtent) / testRadiusMeters) +
                                                     southAxis * ((0.40 * halfExtent) / testRadiusMeters));
    std::uint32_t hotColumnIndex = 0U;
    double bestDot = -2.0;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const auto& direction = grid->cellDirections[column];
        const double dot = direction.coordinateX * offProbeTarget.x + direction.coordinateY * offProbeTarget.y +
                           direction.coordinateZ * offProbeTarget.z;
        if (dot > bestDot) {
            bestDot = dot;
            hotColumnIndex = column;
        }
    }

    world::MaterialFields fields{};
    fields.revision = 1U;
    fields.grid = grid;
    fields.radialLayerCount = radialLayers;
    fields.coreInnerRadiusMeters = 200.0;
    fields.surfaceRadiusMeters.assign(columnCount, testRadiusMeters);
    fields.columnIndexByCell.assign(totalCells, 0U);
    fields.layerIndexByCell.assign(totalCells, 0U);
    fields.innerRadiusMeters.assign(totalCells, 0.0);
    fields.outerRadiusMeters.assign(totalCells, 0.0);
    fields.volumeCubicMeters.assign(totalCells, 0.0);
    fields.centroidMeters.assign(totalCells, {});
    fields.internalEnergyJoules.assign(totalCells, 0.0);
    fields.momentumKilogramMetersPerSecond.assign(totalCells, {});
    fields.componentOffsets.assign(totalCells + 1U, 0U);
    fields.components.resize(totalCells);

    const auto laws = simulation::thermodynamics::defaultComponentLaws();
    std::vector<simulation::thermodynamics::ThermodynamicState> states(totalCells);
    simulation::gravity::GravityMechanics mechanics{};
    mechanics.volumes.resize(totalCells);

    const auto fillCell = [&](std::size_t cellIndex, std::uint32_t column, std::uint32_t layer,
                              double innerRadiusMeters, double outerRadiusMeters, double volume,
                              const core::Vector3Double& direction, double temperatureKelvin) -> bool {
        const double mass = 3300.0 * volume;
        const std::array<world::ComponentMass, 1> mixture{
            world::ComponentMass{simulation::thermodynamics::forsteriteComponent, mass},
        };
        auto evaluated =
            simulation::thermodynamics::evaluateAtPressureAndTemperature(mixture, laws, 0.0, temperatureKelvin);
        if (!evaluated) {
            return false;
        }
        fields.columnIndexByCell[cellIndex] = column;
        fields.layerIndexByCell[cellIndex] = layer;
        fields.innerRadiusMeters[cellIndex] = innerRadiusMeters;
        fields.outerRadiusMeters[cellIndex] = outerRadiusMeters;
        fields.volumeCubicMeters[cellIndex] = volume;
        fields.centroidMeters[cellIndex] = {
            direction.coordinateX * 0.5 * (innerRadiusMeters + outerRadiusMeters),
            direction.coordinateY * 0.5 * (innerRadiusMeters + outerRadiusMeters),
            direction.coordinateZ * 0.5 * (innerRadiusMeters + outerRadiusMeters),
        };
        fields.internalEnergyJoules[cellIndex] = evaluated->internalEnergyJoules;
        fields.componentOffsets[cellIndex] = cellIndex;
        fields.components[cellIndex] = mixture[0];
        evaluated->volumeCubicMeters = volume;
        evaluated->densityKilogramsPerCubicMeter = mass / volume;
        states[cellIndex] = std::move(*evaluated);
        mechanics.volumes[cellIndex].meanAccelerationMetersPerSecondSquared = {0.0, -3.72, 0.0};
        return true;
    };

    if (!fillCell(0U, world::centralCoreColumnSentinel, 0U, 0.0, 200.0, world::centralCoreVolumeCubicMeters(200.0),
                  {0.0, 0.0, 0.0}, 500.0)) {
        return false;
    }
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const double solidAngle = grid->cellSolidAnglesSteradians[column];
        const auto& direction = grid->cellDirections[column];
        const double lowerVolume = world::columnCellVolumeCubicMeters(solidAngle, 200.0, 580.0);
        const double topVolume = world::columnCellVolumeCubicMeters(solidAngle, 580.0, testRadiusMeters);
        const double topTemperature = (column == hotColumnIndex) ? 2200.0 : 500.0;
        if (!fillCell(world::columnCellIndex(column, 0U, radialLayers), column, 0U, 200.0, 580.0, lowerVolume,
                      direction, 500.0) ||
            !fillCell(world::columnCellIndex(column, 1U, radialLayers), column, 1U, 580.0, testRadiusMeters, topVolume,
                      direction, topTemperature)) {
            return false;
        }
    }
    fields.componentOffsets[totalCells] = totalCells;

    auto matter = world::makeMatterView(std::move(fields));
    if (!matter) {
        std::fprintf(stderr, "[local-flow-test] Hot-spot matter invalid: %s\n", matter.error().c_str());
        return false;
    }
    planetRun::PlanetSampleStore store;
    store.replace(planetRun::PlanetSampleStore::Sample{
        .matter = *matter,
        .time = simulation::time::SampleTime{},
        .continuation = planetRun::ProductionContinuation{},
    });
    const auto committed = store.read();
    planetRun::Snapshot hotSpotSnapshot(77U, committed, states, mechanics, (*matter)->reference);

    LocalSurfaceFlowPatch hotSpotPatch{};
    hotSpotPatch.enableAstronomicalForcing = false;
    initializeLocalSurfaceFlowPatch(hotSpotPatch, hotSpotSnapshot, patchCenter, {});
    const double hotSpotVolume = computeTotalMobileVolume(hotSpotPatch);
    std::printf("  [hotspot-detection] column=%u active=%d mobileVol=%.1f m^3 gravity=%.2f m/s^2\n", hotColumnIndex,
                hotSpotPatch.hasActiveMobileFlow ? 1 : 0, hotSpotVolume,
                hotSpotPatch.surfaceGravityMetersPerSecondSquared);
    if (!hotSpotPatch.hasActiveMobileFlow || !(hotSpotVolume > 0.0) ||
        std::abs(hotSpotPatch.surfaceGravityMetersPerSecondSquared - 3.72) > 1.0e-6) {
        std::fprintf(stderr, "[local-flow-test] Failed to detect localized off-probe molten spot or exact gravity.\n");
        return false;
    }

    // 2. Verify invalid gravity (0 m/s^2) fails/zeros cleanly instead of silently inventing 9.81 m/s^2.
    for (auto& volume : mechanics.volumes) {
        volume.meanAccelerationMetersPerSecondSquared = {0.0, 0.0, 0.0};
    }
    planetRun::Snapshot zeroGravitySnapshot(78U, committed, std::move(states), std::move(mechanics),
                                            (*matter)->reference);
    LocalSurfaceFlowPatch invalidGravityPatch{};
    initializeLocalSurfaceFlowPatch(invalidGravityPatch, zeroGravitySnapshot, patchCenter, {});
    if (invalidGravityPatch.hasActiveMobileFlow || invalidGravityPatch.surfaceGravityMetersPerSecondSquared != 0.0) {
        std::fprintf(stderr, "[local-flow-test] Invalid gravity silently fell back to %.2f instead of rejecting.\n",
                     invalidGravityPatch.surfaceGravityMetersPerSecondSquared);
        return false;
    }
    return true;
}

bool checkCameraIndependentPersistentWorldTiles() {
    auto fixture = buildPlanetFixture(42U, 3U, 8U, 2400.0, 0.05, 101U);
    if (!fixture) {
        return false;
    }
    const auto& snapshot = *fixture->snapshot;
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const auto baseClock = snapshot.sample->time.elapsedSeconds.toSimulationClock();

    const glm::dvec3 siteA = glm::normalize(glm::dvec3{0.48, 0.56, 0.675});
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalLocalTangentFrame(siteA, eastAxis, southAxis);
    const auto offsetEast = [&](double meters) {
        return glm::normalize(siteA + eastAxis * (meters / radiusMeters));
    };

    // 1. Audit P0 #3: evolve A for 10 s (200 x 0.05 s), move 400 m east to B at deltaTime = 0, return to A.
    PersistentSurfaceFlowStore store{};
    auto tileA = selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, siteA, 0.0, true);
    if (!tileA || !(*tileA)->hasActiveMobileFlow) {
        std::fprintf(stderr, "[local-flow-test] Initial tile A failed to activate.\n");
        return false;
    }
    auto clock = baseClock;
    for (int step = 0; step < 200; ++step) {
        auto ledger = stepActivePersistentSurfaceFlowTile(store, clock, 0.05);
        if (!ledger) {
            std::fprintf(stderr, "[local-flow-test] Tile A 10s evolution failed: %s\n", ledger.error().c_str());
            return false;
        }
        clock = simulation::time::advanceSimulationClock(clock, 0.05);
    }
    const LocalSurfaceFlowPatch savedStateA = **tileA;

    const glm::dvec3 siteB = offsetEast(400.0);
    auto tileB = selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, siteB, store.sessionElapsedSeconds, true);
    if (!tileB || !(*tileB)->hasActiveMobileFlow || (*tileB)->tileKey == savedStateA.tileKey) {
        std::fprintf(stderr, "[local-flow-test] Tile B at +400 m did not select a distinct active tile.\n");
        return false;
    }
    auto restoredA =
        selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, siteA, store.sessionElapsedSeconds, true);
    if (!restoredA) {
        return false;
    }
    const PatchComparison roundTripComparison = comparePatches(savedStateA, **restoredA);
    std::printf("  [persistence A->B(400m)->A dt=0] RMS=%.4f m maxDiff=%.4f m volDelta=%.3f m^3 bitwise=%d\n",
                roundTripComparison.surfaceRootMeanSquareMeters, roundTripComparison.maximumSurfaceDifferenceMeters,
                roundTripComparison.mobileVolumeDifferenceCubicMeters, roundTripComparison.bitwiseIdentical ? 1 : 0);
    if (roundTripComparison.surfaceRootMeanSquareMeters != 0.0 ||
        roundTripComparison.maximumSurfaceDifferenceMeters != 0.0 ||
        roundTripComparison.mobileVolumeDifferenceCubicMeters != 0.0 || !roundTripComparison.bitwiseIdentical) {
        std::fprintf(stderr, "[local-flow-test] A -> B(400m) -> A at dt=0 lost physical history!\n");
        return false;
    }

    // 2. Short-step series A -> +70m -> +140m -> +210m -> +140m -> +70m -> A at dt = 0.
    for (const double meters : {70.0, 140.0, 210.0, 140.0, 70.0, 0.0}) {
        auto stepTile =
            selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, offsetEast(meters), store.sessionElapsedSeconds);
        if (!stepTile || !(*stepTile)->hasActiveMobileFlow) {
            return false;
        }
    }
    const LocalSurfaceFlowPatch* afterShortSteps = activePersistentSurfaceFlowTile(store);
    if (afterShortSteps == nullptr) {
        return false;
    }
    const PatchComparison shortStepComparison = comparePatches(savedStateA, *afterShortSteps);
    if (!shortStepComparison.bitwiseIdentical || shortStepComparison.surfaceRootMeanSquareMeters != 0.0) {
        std::fprintf(stderr, "[local-flow-test] Short-step series corrupted A!\n");
        return false;
    }

    // 3. Time-advance catch-up: leaving A at t=2s, stepping B for 2s, returning to A at t=4s matches continuous A(4s).
    PersistentSurfaceFlowStore continuousStore{};
    PersistentSurfaceFlowStore visitingStore{};
    auto continuousTileA = selectOrAcquirePersistentSurfaceFlowTile(continuousStore, snapshot, siteA, 0.0, true);
    auto visitingTileA = selectOrAcquirePersistentSurfaceFlowTile(visitingStore, snapshot, siteA, 0.0, true);
    if (!continuousTileA || !visitingTileA) {
        return false;
    }
    auto continuousClock = baseClock;
    auto visitingClock = baseClock;
    for (int step = 0; step < 80; ++step) {
        if (!stepActivePersistentSurfaceFlowTile(continuousStore, continuousClock, 0.05)) {
            return false;
        }
        continuousClock = simulation::time::advanceSimulationClock(continuousClock, 0.05);
    }
    for (int step = 0; step < 40; ++step) {
        if (!stepActivePersistentSurfaceFlowTile(visitingStore, visitingClock, 0.05)) {
            return false;
        }
        visitingClock = simulation::time::advanceSimulationClock(visitingClock, 0.05);
    }
    if (!selectOrAcquirePersistentSurfaceFlowTile(visitingStore, snapshot, siteB, visitingStore.sessionElapsedSeconds,
                                                  true)) {
        return false;
    }
    for (int step = 0; step < 40; ++step) {
        if (!stepActivePersistentSurfaceFlowTile(visitingStore, visitingClock, 0.05)) {
            return false;
        }
        visitingClock = simulation::time::advanceSimulationClock(visitingClock, 0.05);
    }
    auto caughtUpA = selectOrAcquirePersistentSurfaceFlowTile(visitingStore, snapshot, siteA,
                                                              visitingStore.sessionElapsedSeconds, true);
    if (!caughtUpA) {
        return false;
    }
    const PatchComparison catchUpComparison =
        comparePatches(*activePersistentSurfaceFlowTile(continuousStore), **caughtUpA);
    std::printf("  [persistence catch-up 2s->4s] RMS=%.4e m maxDiff=%.4e m bitwise=%d\n",
                catchUpComparison.surfaceRootMeanSquareMeters, catchUpComparison.maximumSurfaceDifferenceMeters,
                catchUpComparison.bitwiseIdentical ? 1 : 0);
    if (!catchUpComparison.bitwiseIdentical || catchUpComparison.surfaceRootMeanSquareMeters != 0.0) {
        std::fprintf(stderr, "[local-flow-test] Catch-up on return to A diverged from continuous A!\n");
        return false;
    }

    // 4. Deterministic domain-atomic LRU bound and session reset on matterRevision change.
    PersistentSurfaceFlowStore boundedStore{};
    boundedStore.maximumCachedActiveTiles = 18U;
    for (int domainIndex = 0; domainIndex < 5; ++domainIndex) {
        if (!selectOrAcquirePersistentSurfaceFlowTile(boundedStore, snapshot, offsetEast(450.0 * domainIndex), 0.0,
                                                      true)) {
            return false;
        }
    }
    if (boundedStore.tiles.size() != 18U || boundedStore.evictedActiveTileCount != 27U) {
        std::fprintf(stderr, "[local-flow-test] Expected 18 cached active tiles and 27 evictions (got %zu, %llu).\n",
                     boundedStore.tiles.size(), static_cast<unsigned long long>(boundedStore.evictedActiveTileCount));
        return false;
    }
    const bool unchangedSession = synchronizePersistentSurfaceFlowStoreSession(
        boundedStore, snapshot.runIdentity, snapshot.sample->matter->fields->revision);
    const bool newRevisionReset = synchronizePersistentSurfaceFlowStoreSession(
        boundedStore, snapshot.runIdentity, snapshot.sample->matter->fields->revision + 1U);
    if (unchangedSession || !newRevisionReset || !boundedStore.tiles.empty() || !boundedStore.archivedTiles.empty()) {
        std::fprintf(stderr, "[local-flow-test] Store session synchronization failed on revision change.\n");
        return false;
    }
    return true;
}

struct OverlayProbeReading {
    bool valid = false;
    double elevationMeters = 0.0;
    float temperatureKelvin = 0.0f;
};

OverlayProbeReading sampleOverlayAtDirection(const surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot,
                                             glm::dvec3 direction) noexcept {
    OverlayProbeReading reading{};
    glm::vec3 albedo{0.0f};
    reading.valid = surfaceExplorer::sampleLocalSurfaceFlowOverlay(
        snapshot, direction, 0.0, 0.0f, glm::vec3{0.0f}, reading.elevationMeters, reading.temperatureKelvin, albedo);
    return reading;
}

bool checkAuditSingleOwnerSeamAndNoTimeSkip(const planetRun::Snapshot& snapshot, core::WorkQueue& workQueue) {
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const auto baseClock = snapshot.sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 siteA{1.0, 0.0, 0.0};
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalLocalTangentFrame(siteA, eastAxis, southAxis);
    const auto offsetEast = [&](double meters) {
        return glm::normalize(siteA + eastAxis * (meters / radiusMeters));
    };

    // 1. Exact audit sequence: evolve A=(1,0,0) for 10 s, pause (deltaTime = 0), sample x = 48 m, visit B(96 m) and
    // B2(128 m), return to x = 48 m, verify exact 0.000000 m / 0.000000 K / 0.000000 m^2/s equality & full catch-up.
    PersistentSurfaceFlowStore store{};
    auto tileA = selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, siteA, 0.0, false, &workQueue);
    if (!tileA || !(*tileA)->hasActiveMobileFlow) {
        return false;
    }
    auto clock = baseClock;
    if (!stepStoreFixedSubsteps(store, clock, 200, 0.05, &workQueue)) {
        return false;
    }

    const glm::dvec3 probeAtFortyEightMeters = offsetEast(48.0);
    auto selectedFromA = selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, probeAtFortyEightMeters,
                                                                  store.sessionElapsedSeconds, false, &workQueue);
    if (!selectedFromA || !(*selectedFromA)->snapshot) {
        return false;
    }
    const OverlayProbeReading overlayFromA =
        sampleOverlayAtDirection(*(*selectedFromA)->snapshot, probeAtFortyEightMeters);
    const PersistentSurfaceFlowPointSample pointFromA =
        samplePersistentSurfaceFlowAtDirection(store, probeAtFortyEightMeters, radiusMeters);

    auto tileAtNinetySixMeters = selectOrAcquirePersistentSurfaceFlowTile(
        store, snapshot, offsetEast(96.0), store.sessionElapsedSeconds, false, &workQueue);
    if (!tileAtNinetySixMeters || !(*tileAtNinetySixMeters)->hasActiveMobileFlow ||
        (*tileAtNinetySixMeters)->tileKey == (*selectedFromA)->tileKey ||
        (*tileAtNinetySixMeters)->cumulativeLedger.substepCount != 200U ||
        !((*tileAtNinetySixMeters)->cumulativeLedger.radiatedEnergyJoules > 0.0)) {
        std::fprintf(stderr,
                     "[local-flow-test] Audit P1 #1: B(96m) skipped catch-up or failed to select distinct tile.\n");
        return false;
    }
    const auto snapshotB = (*tileAtNinetySixMeters)->snapshot;
    auto tileAtStride =
        selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, offsetEast(defaultLocalFlowWorldTileStrideMeters),
                                                 store.sessionElapsedSeconds, false, &workQueue);
    if (!tileAtStride || (*tileAtStride)->tileKey != (*tileAtNinetySixMeters)->tileKey ||
        (*tileAtStride)->cumulativeLedger.substepCount != 200U) {
        return false;
    }

    auto selectedFromB = selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, probeAtFortyEightMeters,
                                                                  store.sessionElapsedSeconds, false, &workQueue);
    if (!selectedFromB || !(*selectedFromB)->snapshot) {
        return false;
    }
    const auto snapshotA = (*selectedFromB)->snapshot;
    const OverlayProbeReading overlayFromB =
        sampleOverlayAtDirection(*(*selectedFromB)->snapshot, probeAtFortyEightMeters);
    const PersistentSurfaceFlowPointSample pointFromB =
        samplePersistentSurfaceFlowAtDirection(store, probeAtFortyEightMeters, radiusMeters);

    const double elevationDifferenceAtFortyEight =
        std::abs(overlayFromA.elevationMeters - overlayFromB.elevationMeters);
    const double temperatureDifferenceAtFortyEight =
        std::abs(static_cast<double>(overlayFromA.temperatureKelvin - overlayFromB.temperatureKelvin));
    const double fluxDifferenceAtFortyEight = glm::length(pointFromA.unitDischargeEastSouthSquareMetersPerSecond -
                                                          pointFromB.unitDischargeEastSouthSquareMetersPerSecond);
    std::printf("  [audit-P1-1 x=48m] fromA=(%.5f m, %.5f K) fromB=(%.5f m, %.5f K) dH=%.6f m dT=%.6f K dQ=%.6f "
                "m^2/s B_substeps=%u\n",
                overlayFromA.elevationMeters, overlayFromA.temperatureKelvin, overlayFromB.elevationMeters,
                overlayFromB.temperatureKelvin, elevationDifferenceAtFortyEight, temperatureDifferenceAtFortyEight,
                fluxDifferenceAtFortyEight, (*tileAtNinetySixMeters)->cumulativeLedger.substepCount);
    if (!overlayFromA.valid || !overlayFromB.valid ||
        std::bit_cast<std::uint64_t>(overlayFromA.elevationMeters) !=
            std::bit_cast<std::uint64_t>(overlayFromB.elevationMeters) ||
        std::bit_cast<std::uint32_t>(overlayFromA.temperatureKelvin) !=
            std::bit_cast<std::uint32_t>(overlayFromB.temperatureKelvin) ||
        !pointFromA.valid || !pointFromB.valid || fluxDifferenceAtFortyEight != 0.0) {
        std::fprintf(stderr, "[local-flow-test] Audit P1 #1 failed exact equality at x=48 m!\n");
        return false;
    }

    // 2. Right on and across the canonical tile seam (x = 64 m): approach from A vs B during pause, plus
    // cross-snapshot.
    double maximumSeamApproachElevationDifference = 0.0;
    double maximumSeamApproachTemperatureDifference = 0.0;
    double maximumSeamApproachFluxDifference = 0.0;
    double maximumCrossSnapshotElevationDifference = 0.0;
    double maximumCrossSnapshotTemperatureDifference = 0.0;
    const auto selectAndSampleFromOrigin = [&](glm::dvec3 originDirection, glm::dvec3 probeDirection,
                                               OverlayProbeReading& overlayOut,
                                               PersistentSurfaceFlowPointSample& pointOut) -> bool {
        if (!selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, originDirection, store.sessionElapsedSeconds,
                                                      false, &workQueue)) {
            return false;
        }
        auto atProbe = selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, probeDirection,
                                                                store.sessionElapsedSeconds, false, &workQueue);
        if (!atProbe || !(*atProbe)->snapshot) {
            return false;
        }
        overlayOut = sampleOverlayAtDirection(*(*atProbe)->snapshot, probeDirection);
        pointOut = samplePersistentSurfaceFlowAtDirection(store, probeDirection, radiusMeters);
        return overlayOut.valid && pointOut.valid;
    };

    const glm::dvec3 siteStrideB = offsetEast(defaultLocalFlowWorldTileStrideMeters);
    for (const double meters : {48.0, 63.0, 63.9, 64.0, 64.1, 65.0, 80.0}) {
        const glm::dvec3 probe = offsetEast(meters);
        OverlayProbeReading firstOverlay{};
        PersistentSurfaceFlowPointSample firstPoint{};
        OverlayProbeReading secondOverlay{};
        PersistentSurfaceFlowPointSample secondPoint{};
        if (!selectAndSampleFromOrigin(siteA, probe, firstOverlay, firstPoint) ||
            !selectAndSampleFromOrigin(siteStrideB, probe, secondOverlay, secondPoint)) {
            return false;
        }
        maximumSeamApproachElevationDifference =
            std::max(maximumSeamApproachElevationDifference,
                     std::abs(firstOverlay.elevationMeters - secondOverlay.elevationMeters));
        maximumSeamApproachTemperatureDifference =
            std::max(maximumSeamApproachTemperatureDifference,
                     std::abs(static_cast<double>(firstOverlay.temperatureKelvin - secondOverlay.temperatureKelvin)));
        maximumSeamApproachFluxDifference = std::max(
            maximumSeamApproachFluxDifference, glm::length(firstPoint.unitDischargeEastSouthSquareMetersPerSecond -
                                                           secondPoint.unitDischargeEastSouthSquareMetersPerSecond));

        const OverlayProbeReading snapshotReadingA = sampleOverlayAtDirection(*snapshotA, probe);
        const OverlayProbeReading snapshotReadingB = sampleOverlayAtDirection(*snapshotB, probe);
        if (!snapshotReadingA.valid || !snapshotReadingB.valid) {
            return false;
        }
        maximumCrossSnapshotElevationDifference =
            std::max(maximumCrossSnapshotElevationDifference,
                     std::abs(snapshotReadingA.elevationMeters - snapshotReadingB.elevationMeters));
        maximumCrossSnapshotTemperatureDifference = std::max(
            maximumCrossSnapshotTemperatureDifference,
            std::abs(static_cast<double>(snapshotReadingA.temperatureKelvin - snapshotReadingB.temperatureKelvin)));
    }
    std::printf("  [audit-P1-1 seam] approachDiff=(%.6f m, %.6f K, %.6f m^2/s) crossSnapDiff=(%.3e m, %.3e K)\n",
                maximumSeamApproachElevationDifference, maximumSeamApproachTemperatureDifference,
                maximumSeamApproachFluxDifference, maximumCrossSnapshotElevationDifference,
                maximumCrossSnapshotTemperatureDifference);
    if (maximumSeamApproachElevationDifference != 0.0 || maximumSeamApproachTemperatureDifference != 0.0 ||
        maximumSeamApproachFluxDifference != 0.0 || !(maximumCrossSnapshotElevationDifference < 1.0e-7) ||
        !(maximumCrossSnapshotTemperatureDifference < 1.0e-3)) {
        std::fprintf(stderr, "[local-flow-test] Audit P1 #1 seam bidirectional consistency failed!\n");
        return false;
    }

    // 3. Coupled cross-seam evolution: co-present adjacent tiles share conservative seam fluxes identically
    // regardless of whether the camera stands in tile A or tile B.
    PersistentSurfaceFlowStore coupledFromA{};
    PersistentSurfaceFlowStore coupledFromB{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(coupledFromA, snapshot, offsetEast(128.0), 0.0, false, &workQueue) ||
        !selectOrAcquirePersistentSurfaceFlowTile(coupledFromA, snapshot, siteA, 0.0, false, &workQueue) ||
        !selectOrAcquirePersistentSurfaceFlowTile(coupledFromB, snapshot, siteA, 0.0, false, &workQueue) ||
        !selectOrAcquirePersistentSurfaceFlowTile(coupledFromB, snapshot, offsetEast(128.0), 0.0, false, &workQueue)) {
        return false;
    }
    auto coupledClockA = baseClock;
    auto coupledClockB = baseClock;
    if (!stepStoreFixedSubsteps(coupledFromA, coupledClockA, 40, 0.05, &workQueue) ||
        !stepStoreFixedSubsteps(coupledFromB, coupledClockB, 40, 0.05, &workQueue)) {
        return false;
    }
    double maximumSeamDischarge = 0.0;
    for (const auto& [seamKey, discharges] : coupledFromA.seamEdgeDischargesSquareMetersPerSecond) {
        static_cast<void>(seamKey);
        for (const double value : discharges) {
            maximumSeamDischarge = std::max(maximumSeamDischarge, std::abs(value));
        }
    }
    const auto* coupledTileAFromA = activePersistentSurfaceFlowTile(coupledFromA);
    auto coupledTileAFromB = selectOrAcquirePersistentSurfaceFlowTile(
        coupledFromB, snapshot, siteA, coupledFromB.sessionElapsedSeconds, false, &workQueue);
    if (coupledTileAFromA == nullptr || !coupledTileAFromB) {
        return false;
    }
    const PatchComparison coupledComparison = comparePatches(*coupledTileAFromA, **coupledTileAFromB);
    std::printf("  [audit-P1-1 coupled-seam] maxSeamQ=%.4e m^2/s orderDiff=%.6f m bitwise=%d\n", maximumSeamDischarge,
                coupledComparison.maximumSurfaceDifferenceMeters, coupledComparison.bitwiseIdentical ? 1 : 0);
    return maximumSeamDischarge > 0.0 && coupledComparison.bitwiseIdentical &&
           coupledComparison.maximumSurfaceDifferenceMeters == 0.0;
}

bool checkAuditHotCacheEvictionPreservesState(const planetRun::Snapshot& snapshot, core::WorkQueue& workQueue) {
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const auto baseClock = snapshot.sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 siteA{1.0, 0.0, 0.0};
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalLocalTangentFrame(siteA, eastAxis, southAxis);
    const auto offsetEast = [&](double meters) {
        return glm::normalize(siteA + eastAxis * (meters / radiusMeters));
    };

    PersistentSurfaceFlowStore store{};
    auto tileA = selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, siteA, 0.0, false, &workQueue);
    if (!tileA || !(*tileA)->hasActiveMobileFlow) {
        return false;
    }
    auto clock = baseClock;
    if (!stepStoreFixedSubsteps(store, clock, 200, 0.05, &workQueue)) {
        return false;
    }

    const LocalSurfaceFlowPatch savedA = **tileA;
    const double savedMobileVolume = computeTotalMobileVolume(savedA);
    const std::uint32_t savedSubsteps = savedA.cumulativeLedger.substepCount;
    const double savedRadiatedJoules = savedA.cumulativeLedger.radiatedEnergyJoules;
    const double savedBoundaryFlux = savedA.cumulativeLedger.boundaryVolumeFluxCubicMeters;

    // Visit 20 distinct active tiles at x = 300 * i (exceeding the 16-tile hot cache cap) during pause (dt = 0).
    for (int visitIndex = 1; visitIndex <= 20; ++visitIndex) {
        auto visited = selectOrAcquirePersistentSurfaceFlowTile(store, snapshot,
                                                                offsetEast(300.0 * static_cast<double>(visitIndex)),
                                                                store.sessionElapsedSeconds, false, &workQueue);
        if (!visited || !(*visited)->hasActiveMobileFlow) {
            return false;
        }
    }
    const bool archivedBeforeReturn = store.archivedTiles.contains(savedA.tileKey);
    const std::size_t hotCountBeforeReturn = store.tiles.size();
    const std::size_t coldCountBeforeReturn = store.archivedTiles.size();

    auto restoredA = selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, siteA, store.sessionElapsedSeconds,
                                                              false, &workQueue);
    if (!restoredA || !(*restoredA)->hasActiveMobileFlow) {
        return false;
    }
    const PatchComparison comparison = comparePatches(savedA, **restoredA);
    const double restoredMobileVolume = computeTotalMobileVolume(**restoredA);
    const bool ledgerBitwise =
        (*restoredA)->cumulativeLedger.substepCount == savedSubsteps &&
        std::bit_cast<std::uint64_t>((*restoredA)->cumulativeLedger.radiatedEnergyJoules) ==
            std::bit_cast<std::uint64_t>(savedRadiatedJoules) &&
        std::bit_cast<std::uint64_t>((*restoredA)->cumulativeLedger.boundaryVolumeFluxCubicMeters) ==
            std::bit_cast<std::uint64_t>(savedBoundaryFlux);

    std::printf("  [audit-P1-2 20-tile-evict] hot=%zu cold=%zu evicted=%llu archivedA=%d dH=%.6f m dT=%.6f K "
                "dVol=%.6f m^3 substeps=%u Q_rad=%.3e J boundaryFlux=%.3f m^3 bitwise=%d\n",
                hotCountBeforeReturn, coldCountBeforeReturn,
                static_cast<unsigned long long>(store.evictedActiveTileCount), archivedBeforeReturn ? 1 : 0,
                comparison.maximumSurfaceDifferenceMeters, comparison.maximumTemperatureDifferenceKelvin,
                restoredMobileVolume - savedMobileVolume, (*restoredA)->cumulativeLedger.substepCount,
                (*restoredA)->cumulativeLedger.radiatedEnergyJoules,
                (*restoredA)->cumulativeLedger.boundaryVolumeFluxCubicMeters,
                (comparison.bitwiseIdentical && ledgerBitwise) ? 1 : 0);

    if (hotCountBeforeReturn != defaultLocalFlowMaximumCachedActiveTiles || !archivedBeforeReturn ||
        store.evictedActiveTileCount < 5U || savedSubsteps != 200U || !comparison.bitwiseIdentical ||
        comparison.maximumSurfaceDifferenceMeters != 0.0 || comparison.maximumTemperatureDifferenceKelvin != 0.0 ||
        !ledgerBitwise) {
        std::fprintf(stderr, "[local-flow-test] Audit P1 #2 lost physical state across 16-tile hot cache eviction!\n");
        return false;
    }
    return true;
}

bool checkAuditMultiBatchCatchUpPastThirtySeconds(const planetRun::Snapshot& snapshot, core::WorkQueue& workQueue) {
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const auto baseClock = snapshot.sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 siteA{1.0, 0.0, 0.0};
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalLocalTangentFrame(siteA, eastAxis, southAxis);
    const glm::dvec3 siteB = glm::normalize(siteA + eastAxis * (400.0 / radiusMeters));

    constexpr std::array<int, 4> targetDurationsSeconds{29, 30, 32, 60};
    std::array<LocalSurfaceFlowPatch, 4> continuousReferences{};

    PersistentSurfaceFlowStore continuousStore{};
    if (!selectOrAcquirePersistentSurfaceFlowTile(continuousStore, snapshot, siteA, 0.0, false, &workQueue)) {
        return false;
    }
    auto continuousClock = baseClock;
    int elapsedSeconds = 0;
    for (std::size_t caseIndex = 0U; caseIndex < targetDurationsSeconds.size(); ++caseIndex) {
        const int targetSeconds = targetDurationsSeconds[caseIndex];
        const int deltaSteps = (targetSeconds - elapsedSeconds) * 20;
        if (!stepStoreFixedSubsteps(continuousStore, continuousClock, deltaSteps, 0.05, &workQueue)) {
            return false;
        }
        elapsedSeconds = targetSeconds;
        continuousReferences[caseIndex] = *activePersistentSurfaceFlowTile(continuousStore);
    }

    for (std::size_t caseIndex = 0U; caseIndex < targetDurationsSeconds.size(); ++caseIndex) {
        const int targetSeconds = targetDurationsSeconds[caseIndex];
        const int expectedSubsteps = targetSeconds * 20;
        PersistentSurfaceFlowStore visitingStore{};
        if (!selectOrAcquirePersistentSurfaceFlowTile(visitingStore, snapshot, siteA, 0.0, false, &workQueue) ||
            !selectOrAcquirePersistentSurfaceFlowTile(visitingStore, snapshot, siteB, 0.0, false, &workQueue)) {
            return false;
        }
        auto visitingClock = baseClock;
        if (!stepStoreFixedSubsteps(visitingStore, visitingClock, expectedSubsteps, 0.05, &workQueue)) {
            return false;
        }
        auto returnedA = selectOrAcquirePersistentSurfaceFlowTile(
            visitingStore, snapshot, siteA, visitingStore.sessionElapsedSeconds, false, &workQueue);
        if (!returnedA) {
            return false;
        }
        const auto& reference = continuousReferences[caseIndex];
        const PatchComparison comparison = comparePatches(reference, **returnedA);
        const bool ledgerMatch =
            (*returnedA)->cumulativeLedger.substepCount == static_cast<std::uint32_t>(expectedSubsteps) &&
            (*returnedA)->cumulativeLedger.substepCount == reference.cumulativeLedger.substepCount &&
            std::bit_cast<std::uint64_t>((*returnedA)->cumulativeLedger.radiatedEnergyJoules) ==
                std::bit_cast<std::uint64_t>(reference.cumulativeLedger.radiatedEnergyJoules);

        // Verify re-selecting A immediately at dt = 0 performs zero extra substeps and stays bitwise identical.
        auto reselectedA = selectOrAcquirePersistentSurfaceFlowTile(
            visitingStore, snapshot, siteA, visitingStore.sessionElapsedSeconds, false, &workQueue);
        if (!reselectedA) {
            return false;
        }
        const PatchComparison reselectComparison = comparePatches(reference, **reselectedA);

        std::printf("  [audit-P1-3 catch-up %2ds] substeps=%u/%u dH=%.6f m dT=%.6f K Q_rad=%.3e J bitwise=%d\n",
                    targetSeconds, (*returnedA)->cumulativeLedger.substepCount, reference.cumulativeLedger.substepCount,
                    comparison.maximumSurfaceDifferenceMeters, comparison.maximumTemperatureDifferenceKelvin,
                    (*returnedA)->cumulativeLedger.radiatedEnergyJoules,
                    (comparison.bitwiseIdentical && reselectComparison.bitwiseIdentical && ledgerMatch) ? 1 : 0);

        if (!comparison.bitwiseIdentical || !reselectComparison.bitwiseIdentical || !ledgerMatch ||
            comparison.maximumSurfaceDifferenceMeters != 0.0 || comparison.maximumTemperatureDifferenceKelvin != 0.0) {
            std::fprintf(stderr, "[local-flow-test] Audit P1 #3 catch-up mismatch at t=%ds!\n", targetSeconds);
            return false;
        }
    }
    return true;
}

bool checkReauditCameraPathInvarianceAndLedgerAccounting(core::WorkQueue& workQueue) {
    // 1. Exact C++23 reproducer from the 4E.1 re-audit: direct(A) vs visit(A -> B(+128m) -> A) at i = 0, 40, 200.
    const auto worldResult =
        planetRun::PlanetModel::initialize(planetRun::Configuration{}, 1U, std::stop_token{}, workQueue);
    if (!worldResult || !*worldResult) {
        std::fprintf(stderr, "[local-flow-test] Re-audit PlanetModel::initialize failed.\n");
        return false;
    }
    const auto& world = **worldResult;
    const auto initialClock = world.sample->time.elapsedSeconds.toSimulationClock();

    PersistentSurfaceFlowStore directStore{};
    PersistentSurfaceFlowStore visitStore{};
    const auto loadTile = [&](PersistentSurfaceFlowStore& store, glm::dvec3 direction) -> LocalSurfaceFlowPatch* {
        auto acquired = selectOrAcquirePersistentSurfaceFlowTile(store, world, direction, 0.0, false, &workQueue);
        return acquired ? *acquired : nullptr;
    };

    const LocalSurfaceFlowPatch* tileA = loadTile(directStore, {1.0, 0.0, 0.0});
    if (tileA == nullptr || !tileA->hasActiveMobileFlow) {
        return false;
    }
    const double radiusMeters = tileA->planetRadiusMeters;
    const auto offsetEast = [&](double meters) {
        return glm::normalize(tileA->centerDirectionUnit + tileA->eastAxisUnit * (meters / radiusMeters));
    };

    if (loadTile(visitStore, offsetEast(0.0)) == nullptr || loadTile(visitStore, offsetEast(128.0)) == nullptr ||
        loadTile(visitStore, offsetEast(0.0)) == nullptr) {
        return false;
    }

    const auto sampleHeightAtFortyEightMeters = [&](const PersistentSurfaceFlowStore& store) {
        const auto sample = samplePersistentSurfaceFlowAtDirection(store, offsetEast(48.0), radiusMeters);
        return sample.valid ? sample.surfaceElevationMeters : std::numeric_limits<double>::quiet_NaN();
    };
    const auto stepOnce = [&](PersistentSurfaceFlowStore& store, double& radiatedOut) -> bool {
        const auto clock = simulation::time::advanceSimulationClock(initialClock, store.sessionElapsedSeconds);
        auto ledger = stepActivePersistentSurfaceFlowTile(store, clock, 0.05, &workQueue);
        if (!ledger) {
            return false;
        }
        radiatedOut = ledger->radiatedEnergyJoules;
        return true;
    };

    bool reproducerPassed = true;
    double cumulativeGroupRadiationJoules = 0.0;
    for (int stepIndex = 0; stepIndex <= 200; ++stepIndex) {
        if (stepIndex > 0) {
            double directRadiation = 0.0;
            double visitRadiation = 0.0;
            if (!stepOnce(directStore, directRadiation) || !stepOnce(visitStore, visitRadiation)) {
                return false;
            }
            cumulativeGroupRadiationJoules += visitRadiation;
        }
        if (stepIndex != 0 && stepIndex != 40 && stepIndex != 200) {
            continue;
        }
        double recordedTileRadiationJoules = 0.0;
        for (const auto& [tileKey, tileEntry] : visitStore.tiles) {
            static_cast<void>(tileKey);
            recordedTileRadiationJoules += tileEntry.patch.cumulativeLedger.radiatedEnergyJoules;
        }
        const double heightDifferenceMeters =
            sampleHeightAtFortyEightMeters(directStore) - sampleHeightAtFortyEightMeters(visitStore);
        std::printf("  [reaudit-P1 direct-vs-visit i=%3d] dH=%.8g m groupRad=%.10g J recordedRad=%.10g J\n", stepIndex,
                    heightDifferenceMeters, cumulativeGroupRadiationJoules, recordedTileRadiationJoules);
        reproducerPassed &= (heightDifferenceMeters == 0.0) &&
                            (std::abs(recordedTileRadiationJoules - cumulativeGroupRadiationJoules) <=
                             1.0e-9 * (1.0 + cumulativeGroupRadiationJoules));
    }
    const PatchComparison directVsVisitComparison =
        comparePatches(*activePersistentSurfaceFlowTile(directStore), *activePersistentSurfaceFlowTile(visitStore));
    reproducerPassed &= directVsVisitComparison.bitwiseIdentical;
    if (!reproducerPassed) {
        std::fprintf(stderr, "[local-flow-test] Re-audit P1 direct-vs-visit or ledger check failed!\n");
        return false;
    }

    // 2. Pre-loaded (west, center, east) with center active vs west active -> exact 0.000000 m in center.
    PersistentSurfaceFlowStore centerActiveStore{};
    PersistentSurfaceFlowStore westActiveStore{};
    if (loadTile(centerActiveStore, offsetEast(-128.0)) == nullptr ||
        loadTile(centerActiveStore, offsetEast(0.0)) == nullptr ||
        loadTile(centerActiveStore, offsetEast(128.0)) == nullptr ||
        loadTile(centerActiveStore, offsetEast(0.0)) == nullptr ||
        loadTile(westActiveStore, offsetEast(-128.0)) == nullptr ||
        loadTile(westActiveStore, offsetEast(0.0)) == nullptr ||
        loadTile(westActiveStore, offsetEast(128.0)) == nullptr ||
        loadTile(westActiveStore, offsetEast(-128.0)) == nullptr) {
        return false;
    }
    double centerGroupRadiation = 0.0;
    double westGroupRadiation = 0.0;
    for (int stepIndex = 0; stepIndex < 200; ++stepIndex) {
        double stepCenterRadiation = 0.0;
        double stepWestRadiation = 0.0;
        if (!stepOnce(centerActiveStore, stepCenterRadiation) || !stepOnce(westActiveStore, stepWestRadiation)) {
            return false;
        }
        centerGroupRadiation += stepCenterRadiation;
        westGroupRadiation += stepWestRadiation;
    }
    const WorldSurfaceFlowTileKey centerKey = tileA->tileKey;
    const auto centerInFirst = centerActiveStore.tiles.find(centerKey);
    const auto centerInSecond = westActiveStore.tiles.find(centerKey);
    if (centerInFirst == centerActiveStore.tiles.end() || centerInSecond == westActiveStore.tiles.end()) {
        return false;
    }
    const PatchComparison focusComparison = comparePatches(centerInFirst->second.patch, centerInSecond->second.patch);
    double centerRecordedRadiation = 0.0;
    for (const auto& [tileKey, tileEntry] : centerActiveStore.tiles) {
        static_cast<void>(tileKey);
        centerRecordedRadiation += tileEntry.patch.cumulativeLedger.radiatedEnergyJoules;
    }
    double westRecordedRadiation = 0.0;
    for (const auto& [tileKey, tileEntry] : westActiveStore.tiles) {
        static_cast<void>(tileKey);
        westRecordedRadiation += tileEntry.patch.cumulativeLedger.radiatedEnergyJoules;
    }
    std::printf("  [reaudit-P1 west-center-east] centerDiff=%.6f m bitwise=%d centerRadErr=%.3e westRadErr=%.3e\n",
                focusComparison.maximumSurfaceDifferenceMeters, focusComparison.bitwiseIdentical ? 1 : 0,
                std::abs(centerRecordedRadiation - centerGroupRadiation) / (1.0 + centerGroupRadiation),
                std::abs(westRecordedRadiation - westGroupRadiation) / (1.0 + westGroupRadiation));
    if (!focusComparison.bitwiseIdentical || focusComparison.maximumSurfaceDifferenceMeters != 0.0 ||
        std::abs(centerRecordedRadiation - centerGroupRadiation) > 1.0e-9 * (1.0 + centerGroupRadiation) ||
        std::abs(westRecordedRadiation - westGroupRadiation) > 1.0e-9 * (1.0 + westGroupRadiation)) {
        std::fprintf(stderr, "[local-flow-test] Re-audit P1 (west, center, east) focus invariance failed!\n");
        return false;
    }

    // 3. Evicting a neighbor tile past the 16-tile hot cap changes A by 0.000000 m and preserves B's ledger on restore.
    PersistentSurfaceFlowStore continuousDirectStore{};
    PersistentSurfaceFlowStore continuousPairStore{};
    PersistentSurfaceFlowStore evictionStore{};
    if (loadTile(continuousDirectStore, offsetEast(0.0)) == nullptr ||
        loadTile(continuousPairStore, offsetEast(0.0)) == nullptr ||
        loadTile(continuousPairStore, offsetEast(128.0)) == nullptr ||
        loadTile(continuousPairStore, offsetEast(0.0)) == nullptr ||
        loadTile(evictionStore, offsetEast(0.0)) == nullptr || loadTile(evictionStore, offsetEast(128.0)) == nullptr ||
        loadTile(evictionStore, offsetEast(0.0)) == nullptr) {
        return false;
    }
    auto continuousDirectClock = initialClock;
    auto continuousPairClock = initialClock;
    auto evictionClock = initialClock;
    if (!stepStoreFixedSubsteps(continuousDirectStore, continuousDirectClock, 200, 0.05, &workQueue) ||
        !stepStoreFixedSubsteps(continuousPairStore, continuousPairClock, 200, 0.05, &workQueue) ||
        !stepStoreFixedSubsteps(evictionStore, evictionClock, 100, 0.05, &workQueue)) {
        return false;
    }
    for (int distantIndex = 2; distantIndex <= 21; ++distantIndex) {
        if (!selectOrAcquirePersistentSurfaceFlowTile(evictionStore, world,
                                                      offsetEast(300.0 * static_cast<double>(distantIndex)),
                                                      evictionStore.sessionElapsedSeconds, false, &workQueue)) {
            return false;
        }
    }
    const WorldSurfaceFlowTileKey neighborKey = quantizeWorldSurfaceFlowTileKey(
        world.runIdentity, world.sample->matter->fields->revision, offsetEast(128.0), radiusMeters);
    const bool neighborArchived = evictionStore.archivedTiles.contains(neighborKey);
    if (!selectOrAcquirePersistentSurfaceFlowTile(evictionStore, world, offsetEast(0.0),
                                                  evictionStore.sessionElapsedSeconds, false, &workQueue) ||
        !stepStoreFixedSubsteps(evictionStore, evictionClock, 100, 0.05, &workQueue)) {
        return false;
    }
    const PatchComparison evictionAComparison = comparePatches(*activePersistentSurfaceFlowTile(continuousDirectStore),
                                                               *activePersistentSurfaceFlowTile(evictionStore));
    auto restoredB = selectOrAcquirePersistentSurfaceFlowTile(evictionStore, world, offsetEast(128.0),
                                                              evictionStore.sessionElapsedSeconds, false, &workQueue);
    const auto continuousBIterator = continuousPairStore.tiles.find(neighborKey);
    if (!restoredB || continuousBIterator == continuousPairStore.tiles.end()) {
        return false;
    }
    const PatchComparison evictionBComparison = comparePatches(continuousBIterator->second.patch, **restoredB);
    const double restoredBLedgerError =
        std::abs((*restoredB)->cumulativeLedger.radiatedEnergyJoules -
                 continuousBIterator->second.patch.cumulativeLedger.radiatedEnergyJoules) /
        (1.0 + continuousBIterator->second.patch.cumulativeLedger.radiatedEnergyJoules);
    std::printf("  [reaudit-P1 neighbor-eviction] archivedB=%d dH_A=%.6f m bitA=%d dH_B=%.6f m bitB=%d radErrB=%.3e\n",
                neighborArchived ? 1 : 0, evictionAComparison.maximumSurfaceDifferenceMeters,
                evictionAComparison.bitwiseIdentical ? 1 : 0, evictionBComparison.maximumSurfaceDifferenceMeters,
                evictionBComparison.bitwiseIdentical ? 1 : 0, restoredBLedgerError);
    if (!neighborArchived || !evictionAComparison.bitwiseIdentical || !evictionBComparison.bitwiseIdentical ||
        restoredBLedgerError > 1.0e-12) {
        std::fprintf(stderr, "[local-flow-test] Re-audit P1 neighbor eviction invariance failed!\n");
        return false;
    }

    // 4. Crossing a cube-face boundary edge (+X face 0 vs +Z face 4): visiting cross-face neighbor yields 0.000000 m.
    const double faceOffsetRadians = 40.0 / radiusMeters;
    const glm::dvec3 faceZeroSite = glm::normalize(glm::dvec3{1.0, 0.0, 1.0 - faceOffsetRadians});
    const glm::dvec3 faceFourNeighbor = glm::normalize(glm::dvec3{1.0 - faceOffsetRadians, 0.0, 1.0});
    PersistentSurfaceFlowStore faceDirectStore{};
    PersistentSurfaceFlowStore faceVisitStore{};
    const auto* faceDirectTile = loadTile(faceDirectStore, faceZeroSite);
    const auto* faceVisitTile = loadTile(faceVisitStore, faceZeroSite);
    const auto* faceCrossNeighbor = loadTile(faceVisitStore, faceFourNeighbor);
    const auto* faceReturnTile = loadTile(faceVisitStore, faceZeroSite);
    if (faceDirectTile == nullptr || faceVisitTile == nullptr || faceCrossNeighbor == nullptr ||
        faceReturnTile == nullptr ||
        faceDirectTile->tileKey.cubeFaceIndex == faceCrossNeighbor->tileKey.cubeFaceIndex) {
        std::fprintf(stderr, "[local-flow-test] Failed to straddle a cube-face seam for cross-face test.\n");
        return false;
    }
    auto faceDirectClock = initialClock;
    auto faceVisitClock = initialClock;
    if (!stepStoreFixedSubsteps(faceDirectStore, faceDirectClock, 100, 0.05, &workQueue) ||
        !stepStoreFixedSubsteps(faceVisitStore, faceVisitClock, 100, 0.05, &workQueue)) {
        return false;
    }
    const PatchComparison crossFaceComparison = comparePatches(*activePersistentSurfaceFlowTile(faceDirectStore),
                                                               *activePersistentSurfaceFlowTile(faceVisitStore));
    std::printf("  [reaudit-P1 cube-face-seam] faces=(%u,%u) dH=%.6f m bitwise=%d\n",
                faceDirectTile->tileKey.cubeFaceIndex, faceCrossNeighbor->tileKey.cubeFaceIndex,
                crossFaceComparison.maximumSurfaceDifferenceMeters, crossFaceComparison.bitwiseIdentical ? 1 : 0);
    return crossFaceComparison.bitwiseIdentical && crossFaceComparison.maximumSurfaceDifferenceMeters == 0.0;
}

bool checkPhysicalLaplaceTidesCoriolisAndBaroclinicDriving() {
    auto fixture = buildPlanetFixture(42U, 2U, 8U, 2600.0, 0.0);
    if (!fixture || !fixture->snapshot) {
        return false;
    }
    const auto initialClock = fixture->snapshot->sample->time.elapsedSeconds.toSimulationClock();

    // 1. Rotary Laplace barotropic tidal velocity: strong (~2-6 m/s) in Hadean magma ocean, zero when astronomy off.
    LocalSurfaceFlowPatch tidalPatch{};
    initializeLocalSurfaceFlowPatch(tidalPatch, *fixture->snapshot, glm::normalize(glm::dvec3{0.6, 0.5, 0.62}),
                                    initialClock);
    const LocalAstronomicalTidalForcing forcing = evaluateLocalAstronomicalTidalForcing(tidalPatch, initialClock);
    const glm::dvec3 magmaVelocity = evaluateForcedLaplaceTidalVelocityMetersPerSecond(
        forcing, tidalPatch.planetRadiusMeters, tidalPatch.centerDirectionUnit, 16.0, 1.0, 2900.0, 0.0025);
    const glm::dvec3 viscousVelocity = evaluateForcedLaplaceTidalVelocityMetersPerSecond(
        forcing, tidalPatch.planetRadiusMeters, tidalPatch.centerDirectionUnit, 4.0, 1.0e5, 2900.0, 0.0025);
    const glm::dvec3 zeroForcingVelocity = evaluateForcedLaplaceTidalVelocityMetersPerSecond(
        LocalAstronomicalTidalForcing{}, tidalPatch.planetRadiusMeters, tidalPatch.centerDirectionUnit, 16.0, 1.0,
        2900.0, 0.0025);
    const double magmaSpeed = glm::length(magmaVelocity);
    const double viscousSpeed = glm::length(viscousVelocity);
    const double zeroSpeed = glm::length(zeroForcingVelocity);

    // 2. Coriolis sign check: eastward flow deflects south (+q_south) in Northern Hemisphere, north in Southern.
    LocalSurfaceFlowPatch northPatch{};
    LocalSurfaceFlowPatch southPatch{};
    initializeLocalSurfaceFlowPatch(northPatch, *fixture->snapshot, glm::normalize(glm::dvec3{0.7, 0.7, 0.14}),
                                    initialClock);
    initializeLocalSurfaceFlowPatch(southPatch, *fixture->snapshot, glm::normalize(glm::dvec3{0.7, -0.7, 0.14}),
                                    initialClock);
    const std::uint32_t side = northPatch.gridSideCells;
    std::ranges::fill(northPatch.state.edgeUnitDischargesSquareMetersPerSecond, 0.0);
    std::ranges::fill(southPatch.state.edgeUnitDischargesSquareMetersPerSecond, 0.0);
    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column + 1U < side; ++column) {
            northPatch.state.edgeUnitDischargesSquareMetersPerSecond[horizontalInternalEdgeIndex(row, column, side)] =
                50.0;
            southPatch.state.edgeUnitDischargesSquareMetersPerSecond[horizontalInternalEdgeIndex(row, column, side)] =
                50.0;
        }
    }
    std::vector<double> scratch{};
    const LocalAstronomicalTidalForcing northForcing = evaluateLocalAstronomicalTidalForcing(northPatch, initialClock);
    const LocalAstronomicalTidalForcing southForcing = evaluateLocalAstronomicalTidalForcing(southPatch, initialClock);
    advancePatchMomentumPreStep(northPatch, northForcing, 10.0, scratch);
    advancePatchMomentumPreStep(southPatch, southForcing, 10.0, scratch);
    const double northDeflectedSouthDischarge =
        northPatch.state.edgeUnitDischargesSquareMetersPerSecond[verticalInternalEdgeIndex(side / 2U, side / 2U, side)];
    const double southDeflectedSouthDischarge =
        southPatch.state.edgeUnitDischargesSquareMetersPerSecond[verticalInternalEdgeIndex(side / 2U, side / 2U, side)];

    // 3. Boussinesq baroclinic buoyancy check: lateral temperature gradient drives horizontal flow on a flat closed
    // bed.
    LocalSurfaceFlowPatch baroclinicPatch{};
    baroclinicPatch.enableAstronomicalForcing = false;
    initializeLocalSurfaceFlowPatch(baroclinicPatch, *fixture->snapshot, glm::dvec3{0.0, 0.0, 1.0}, initialClock);
    for (auto& cell : baroclinicPatch.state.cells) {
        cell.boundaryRelaxationRatePerSecond = 0.0;
    }
    std::ranges::fill(baroclinicPatch.cellOpenBoundaryMask, 0U);
    baroclinicPatch.solverConfiguration.enableThermalEvolution = false;
    baroclinicPatch.solverConfiguration.enablePhaseExchange = false;
    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t index = static_cast<std::size_t>(row) * side + column;
            baroclinicPatch.state.cells[index].temperatureKelvin += (column < side / 2U) ? 120.0 : -120.0;
        }
    }
    SurfaceFlowWorkspace workspace{};
    SurfaceFlowState rollback{};
    auto baroclinicLedger =
        stepLocalSurfaceFlowPatch(baroclinicPatch, initialClock, 0.50, &workspace, nullptr, &rollback);
    if (!baroclinicLedger) {
        return false;
    }

    std::printf("  [physical-driving] LaplaceMagma=%.2f m/s viscous=%.4f m/s zero=%.1f m/s | "
                "Coriolis(N=%+.4f, S=%+.4f m^2/s) | baroclinicMaxQ=%.4e m^2/s alpha=%.2e /K\n",
                magmaSpeed, viscousSpeed, zeroSpeed, northDeflectedSouthDischarge, southDeflectedSouthDischarge,
                baroclinicLedger->maximumUnitDischargeSquareMetersPerSecond,
                baroclinicPatch.cellThermalExpansivitiesPerKelvin.front());

    return (magmaSpeed > 1.0 && magmaSpeed < 10.0) && (viscousSpeed < 0.05) && (zeroSpeed == 0.0) &&
           (northDeflectedSouthDischarge > 0.05) && (southDeflectedSouthDischarge < -0.05) &&
           (baroclinicLedger->maximumUnitDischargeSquareMetersPerSecond > 1.0e-3) &&
           (baroclinicPatch.cellThermalExpansivitiesPerKelvin.front() > 1.0e-6);
}

bool checkRadiativeMagmaSkinPhysicsAndEnergyConservation(const planetRun::Snapshot& snapshot,
                                                         core::WorkQueue& workQueue) {
    const auto initialClock = snapshot.sample->time.elapsedSeconds.toSimulationClock();
    const auto& grid = *snapshot.sample->matter->grid;
    const auto& fields = *snapshot.sample->matter->fields;

    std::uint32_t hottestColumn = 0U;
    double hottestTemperatureKelvin = -1.0;
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        const double temperature =
            snapshot.material[world::surfaceCellIndex(column, fields.radialLayerCount)].temperatureKelvin;
        if (temperature > hottestTemperatureKelvin) {
            hottestTemperatureKelvin = temperature;
            hottestColumn = column;
        }
    }
    const auto& hottestDirection = grid.cellDirections[hottestColumn];
    const glm::dvec3 site{hottestDirection.coordinateX, hottestDirection.coordinateY, hottestDirection.coordinateZ};

    // 1. Exact First-Law Energy Conservation on closed active-flow basin (waves + divergence/shear tearing + advection
    // + radiative cooling + substrate conduction + viscous heating).
    LocalSurfaceFlowPatch closedActivePatch{};
    closedActivePatch.enableAstronomicalForcing = true;
    initializeLocalSurfaceFlowPatch(closedActivePatch, snapshot, site, initialClock);
    if (!closedActivePatch.hasActiveMobileFlow) {
        return false;
    }
    for (auto& cell : closedActivePatch.state.cells) {
        cell.boundaryRelaxationRatePerSecond = 0.0;
    }
    std::ranges::fill(closedActivePatch.cellOpenBoundaryMask, 0U);
    closedActivePatch.solverConfiguration.enableThermalEvolution = true;
    closedActivePatch.solverConfiguration.enablePhaseExchange = false;

    const double initialEnergyJoules = computePatchTotalTwoLayerThermalEnergyJoules(closedActivePatch);
    SurfaceFlowWorkspace workspace{};
    SurfaceFlowState rollback{};
    auto closedLedger =
        stepLocalSurfaceFlowPatch(closedActivePatch, initialClock, 5.0, &workspace, &workQueue, &rollback, 0U, false);
    if (!closedLedger) {
        std::fprintf(stderr, "[local-flow-test] Closed skin energy check step failed: %s\n",
                     closedLedger.error().c_str());
        return false;
    }
    const double finalEnergyJoules = computePatchTotalTwoLayerThermalEnergyJoules(closedActivePatch);
    const double expectedDeltaEnergyJoules =
        closedLedger->viscousDissipationEnergyJoules + closedLedger->absorbedSolarEnergyJoules +
        closedLedger->substrateConductionEnergyJoules - closedLedger->radiatedEnergyJoules;
    const double actualDeltaEnergyJoules = finalEnergyJoules - initialEnergyJoules;
    const double energyResidualJoules = std::abs(actualDeltaEnergyJoules - expectedDeltaEnergyJoules);
    const double relativeEnergyError =
        energyResidualJoules / std::max({std::abs(expectedDeltaEnergyJoules), std::abs(initialEnergyJoules), 1.0});
    const double relativeChangeError = energyResidualJoules / std::max(std::abs(expectedDeltaEnergyJoules), 1.0);
    std::printf("  [skin-energy-conservation] dE_actual=%.6e J dE_expected=%.6e J relErrTotal=%.3e relErrFlux=%.3e\n",
                actualDeltaEnergyJoules, expectedDeltaEnergyJoules, relativeEnergyError, relativeChangeError);
    if (!(relativeEnergyError < 1.0e-12 && relativeChangeError < 1.0e-8)) {
        std::fprintf(stderr, "[local-flow-test] Two-layer thermal skin violated First-Law energy conservation!\n");
        return false;
    }

    // 2. Quiescent uniform flat closed basin WITH enableThermalEvolution == true:
    // T_skin cools uniformly below T_bulk while horizontal velocity stays exact bitwise zero.
    LocalSurfaceFlowPatch quiescentCoolingPatch = closedActivePatch;
    quiescentCoolingPatch.enableAstronomicalForcing = false;
    const double uniformBulkTemperature = quiescentCoolingPatch.state.cells.front().temperatureKelvin;
    const auto uniformReferenceCell = quiescentCoolingPatch.state.cells.front();
    std::ranges::fill(quiescentCoolingPatch.cellBaseElevationsMeters, 0.0);
    std::ranges::fill(quiescentCoolingPatch.cellInitialBedsMeters, -16.0);
    std::ranges::fill(quiescentCoolingPatch.cellInitialGlobalTangentVelocitiesMetersPerSecond, glm::dvec3{0.0});
    std::ranges::fill(quiescentCoolingPatch.state.edgeUnitDischargesSquareMetersPerSecond, 0.0);
    std::ranges::fill(quiescentCoolingPatch.cellSkinTemperaturesKelvin, uniformBulkTemperature);
    for (auto& cell : quiescentCoolingPatch.state.cells) {
        cell = uniformReferenceCell;
        cell.bedElevationMeters = -16.0;
        cell.mobileDepthMeters = 16.0;
        cell.temperatureKelvin = uniformBulkTemperature;
        cell.boundaryPrescribedHeadMeters = 0.0;
        cell.boundaryRelaxationRatePerSecond = 0.0;
    }
    auto quiescentLedger = stepLocalSurfaceFlowPatch(quiescentCoolingPatch, initialClock, 2.0, &workspace, &workQueue,
                                                     &rollback, 0U, false);
    if (!quiescentLedger) {
        return false;
    }
    double quiescentSquaredElevationSum = 0.0;
    double minimumQuiescentSkin = 1.0e9;
    double maximumQuiescentSkin = 0.0;
    for (std::size_t index = 0U; index < quiescentCoolingPatch.state.cells.size(); ++index) {
        const auto& cell = quiescentCoolingPatch.state.cells[index];
        const double deviation = cell.bedElevationMeters + cell.mobileDepthMeters;
        quiescentSquaredElevationSum += deviation * deviation;
        minimumQuiescentSkin = std::min(minimumQuiescentSkin, quiescentCoolingPatch.cellSkinTemperaturesKelvin[index]);
        maximumQuiescentSkin = std::max(maximumQuiescentSkin, quiescentCoolingPatch.cellSkinTemperaturesKelvin[index]);
    }
    const double quiescentRootMeanSquareMeters =
        std::sqrt(quiescentSquaredElevationSum / static_cast<double>(quiescentCoolingPatch.state.cells.size()));
    std::printf("  [skin-quiescent-cooling] RMS=%.3e m maxQ=%.3e m^2/s skinRange=[%.3f, %.3f] K bulk=%.3f K\n",
                quiescentRootMeanSquareMeters, quiescentLedger->maximumUnitDischargeSquareMetersPerSecond,
                minimumQuiescentSkin, maximumQuiescentSkin,
                quiescentCoolingPatch.state.cells.front().temperatureKelvin);
    if (quiescentRootMeanSquareMeters > 1.0e-15 ||
        quiescentLedger->maximumUnitDischargeSquareMetersPerSecond > 1.0e-12 ||
        !(maximumQuiescentSkin < quiescentCoolingPatch.state.cells.front().temperatureKelvin - 50.0) ||
        !(std::abs(maximumQuiescentSkin - minimumQuiescentSkin) < 1.0e-9)) {
        std::fprintf(stderr, "[local-flow-test] Quiescent flat basin skin cooling broke zero-motion or uniformity!\n");
        return false;
    }

    // 3. Dry cell invariant (elevated dry rock island with mobileDepth == 0 => T_skin == T_bulk) and Year-0 live magma
    // skin contrast (+30 s, +60 s).
    LocalSurfaceFlowPatch dryCellCheckPatch = quiescentCoolingPatch;
    dryCellCheckPatch.state.cells[0U].bedElevationMeters = 10.0;
    dryCellCheckPatch.state.cells[0U].mobileDepthMeters = 0.0;
    dryCellCheckPatch.cellSkinTemperaturesKelvin[0U] = 1000.0;
    auto dryLedger =
        stepLocalSurfaceFlowPatch(dryCellCheckPatch, initialClock, 0.05, &workspace, nullptr, &rollback, 0U, false);
    if (!dryLedger ||
        dryCellCheckPatch.cellSkinTemperaturesKelvin[0U] != dryCellCheckPatch.state.cells[0U].temperatureKelvin) {
        std::fprintf(stderr, "[local-flow-test] Dry cell failed T_skin == T_bulk invariant!\n");
        return false;
    }

    PersistentSurfaceFlowStore singleThreadStore{};
    PersistentSurfaceFlowStore multiThreadStore{};
    auto singleTile = selectOrAcquirePersistentSurfaceFlowTile(singleThreadStore, snapshot, site, 0.0, false, nullptr);
    auto multiTile = selectOrAcquirePersistentSurfaceFlowTile(multiThreadStore, snapshot, site, 0.0, false, &workQueue);
    if (!singleTile || !multiTile) {
        return false;
    }
    auto singleClock = initialClock;
    auto multiClock = initialClock;
    if (!stepStoreFixedSubsteps(singleThreadStore, singleClock, 600, 0.05, nullptr) ||
        !stepStoreFixedSubsteps(multiThreadStore, multiClock, 600, 0.05, &workQueue)) {
        return false;
    }
    const PatchComparison threadDeterminism = comparePatches(**singleTile, **multiTile);
    const auto computeSkinStats = [](const LocalSurfaceFlowPatch& patch, double& minimumOut, double& maximumOut,
                                     double& meanOut, double& standardDeviationOut) {
        minimumOut = 1.0e9;
        maximumOut = 0.0;
        double sum = 0.0;
        double squaredSum = 0.0;
        for (const double skinTemperature : patch.cellSkinTemperaturesKelvin) {
            minimumOut = std::min(minimumOut, skinTemperature);
            maximumOut = std::max(maximumOut, skinTemperature);
            sum += skinTemperature;
            squaredSum += skinTemperature * skinTemperature;
        }
        const double count = static_cast<double>(std::max<std::size_t>(1U, patch.cellSkinTemperaturesKelvin.size()));
        meanOut = sum / count;
        standardDeviationOut = std::sqrt(std::max(0.0, squaredSum / count - meanOut * meanOut));
    };
    double minimumSkinThirty = 0.0;
    double maximumSkinThirty = 0.0;
    double meanSkinThirty = 0.0;
    double standardDeviationThirty = 0.0;
    computeSkinStats(**multiTile, minimumSkinThirty, maximumSkinThirty, meanSkinThirty, standardDeviationThirty);

    if (!stepStoreFixedSubsteps(multiThreadStore, multiClock, 600, 0.05, &workQueue)) {
        return false;
    }
    double minimumSkinSixty = 0.0;
    double maximumSkinSixty = 0.0;
    double meanSkinSixty = 0.0;
    double standardDeviationSixty = 0.0;
    computeSkinStats(**multiTile, minimumSkinSixty, maximumSkinSixty, meanSkinSixty, standardDeviationSixty);
    std::printf("  [skin-year0-contrast] T_bulk=%.1f K | t=+30s skin=[%.1f, %.1f] K mean=%.1f K std=%.1f K | "
                "t=+60s skin=[%.1f, %.1f] K mean=%.1f K std=%.1f K | 1T==4T bitwise=%d\n",
                hottestTemperatureKelvin, minimumSkinThirty, maximumSkinThirty, meanSkinThirty, standardDeviationThirty,
                minimumSkinSixty, maximumSkinSixty, meanSkinSixty, standardDeviationSixty,
                threadDeterminism.bitwiseIdentical ? 1 : 0);

    // Also verify the published horizon-unified magma-crust overlay preserves > 350 K dark-raft vs incandescent-rift
    // thermal contrast at t = +60 s rather than fading into a flat uniform surface.
    const auto sixtySecondSnapshot = (*multiTile)->snapshot;
    double overlayMinSixty = 1.0e9;
    double overlayMaxSixty = 0.0;
    double overlaySumSixty = 0.0;
    double overlaySquaredSumSixty = 0.0;
    std::size_t overlaySampleCount = 0U;
    if (sixtySecondSnapshot) {
        for (int row = -20; row <= 20; row += 2) {
            for (int column = -20; column <= 20; column += 2) {
                const glm::dvec3 probeDirection =
                    glm::normalize(sixtySecondSnapshot->centerDirectionUnit +
                                   sixtySecondSnapshot->eastAxisUnit *
                                       (static_cast<double>(column) / sixtySecondSnapshot->planetRadiusMeters) +
                                   sixtySecondSnapshot->southAxisUnit *
                                       (static_cast<double>(row) / sixtySecondSnapshot->planetRadiusMeters));
                double sampledElevation = 0.0;
                float sampledTemperature = 0.0f;
                glm::vec3 sampledAlbedo{0.0f};
                if (surfaceExplorer::sampleLocalSurfaceFlowOverlay(*sixtySecondSnapshot, probeDirection, 0.0, 2400.0f,
                                                                   glm::vec3{0.06f}, sampledElevation,
                                                                   sampledTemperature, sampledAlbedo)) {
                    const double temperatureDouble = static_cast<double>(sampledTemperature);
                    overlayMinSixty = std::min(overlayMinSixty, temperatureDouble);
                    overlayMaxSixty = std::max(overlayMaxSixty, temperatureDouble);
                    overlaySumSixty += temperatureDouble;
                    overlaySquaredSumSixty += temperatureDouble * temperatureDouble;
                    ++overlaySampleCount;
                }
            }
        }
    }
    const double overlayMeanSixty =
        overlaySampleCount > 0U ? (overlaySumSixty / static_cast<double>(overlaySampleCount)) : 0.0;
    const double overlayStdSixty =
        overlaySampleCount > 0U
            ? std::sqrt(std::max(0.0, overlaySquaredSumSixty / static_cast<double>(overlaySampleCount) -
                                          overlayMeanSixty * overlayMeanSixty))
            : 0.0;
    std::printf("  [skin-year0-crust-overlay] t=+60s range=[%.1f, %.1f] K std=%.1f K\n", overlayMinSixty,
                overlayMaxSixty, overlayStdSixty);

    // 4. Unvisited +-64 m display-apron smoothness check on a +0.22 m wave over an isolated base tile:
    // verify zero step cliff across unvisited tile edges (< 0.04 m per 2 m cell step) while owned cells stay 0.000000
    // m.
    PersistentSurfaceFlowStore isolatedApronStore{};
    auto apronBaseTile =
        selectOrAcquirePersistentSurfaceFlowTile(isolatedApronStore, snapshot, site, 0.0, false, &workQueue);
    if (!apronBaseTile) {
        return false;
    }
    LocalSurfaceFlowPatch activePatchForSeam = **apronBaseTile;
    isolatedApronStore.tiles.clear();
    for (auto& cell : activePatchForSeam.state.cells) {
        cell.mobileDepthMeters += 0.22;
    }
    const auto seamSnapshot = publishPersistentSurfaceFlowNeighborhoodSnapshot(isolatedApronStore, activePatchForSeam,
                                                                               ++isolatedApronStore.nextPatchRevision);
    if (!seamSnapshot || seamSnapshot->gridSideCells != 128U) {
        return false;
    }
    const auto& baseOverlay = activePatchForSeam.neighborhoodBaseOverlay;
    double maximumUnvisitedSeamStepMeters = 0.0;
    for (std::uint32_t row = 32U; row < 96U; ++row) {
        for (const std::uint32_t pairColumn : {31U, 95U}) {
            const std::size_t leftIndex = static_cast<std::size_t>(row) * 128U + pairColumn;
            const std::size_t rightIndex = leftIndex + 1U;
            const double leftDelta =
                seamSnapshot->surfaceElevationMeters[leftIndex] - baseOverlay.surfaceElevationMeters[leftIndex];
            const double rightDelta =
                seamSnapshot->surfaceElevationMeters[rightIndex] - baseOverlay.surfaceElevationMeters[rightIndex];
            maximumUnvisitedSeamStepMeters = std::max(maximumUnvisitedSeamStepMeters, std::abs(rightDelta - leftDelta));
        }
    }
    for (std::uint32_t column = 32U; column < 96U; ++column) {
        for (const std::uint32_t pairRow : {31U, 95U}) {
            const std::size_t topIndex = static_cast<std::size_t>(pairRow) * 128U + column;
            const std::size_t bottomIndex = topIndex + 128U;
            const double topDelta =
                seamSnapshot->surfaceElevationMeters[topIndex] - baseOverlay.surfaceElevationMeters[topIndex];
            const double bottomDelta =
                seamSnapshot->surfaceElevationMeters[bottomIndex] - baseOverlay.surfaceElevationMeters[bottomIndex];
            maximumUnvisitedSeamStepMeters = std::max(maximumUnvisitedSeamStepMeters, std::abs(bottomDelta - topDelta));
        }
    }
    // Check maximum 2 m step across the entire 24 m quintic apron ramp (columns 95 -> 108).
    for (std::uint32_t column = 95U; column < 112U; ++column) {
        const std::size_t firstIndex = 64U * 128U + column;
        const std::size_t secondIndex = firstIndex + 1U;
        const double firstDelta =
            seamSnapshot->surfaceElevationMeters[firstIndex] - baseOverlay.surfaceElevationMeters[firstIndex];
        const double secondDelta =
            seamSnapshot->surfaceElevationMeters[secondIndex] - baseOverlay.surfaceElevationMeters[secondIndex];
        maximumUnvisitedSeamStepMeters = std::max(maximumUnvisitedSeamStepMeters, std::abs(secondDelta - firstDelta));
    }
    std::printf("  [unvisited-64m-apron] injectedWave=+0.220 m maxSingleCellSeamStep=%.4f m (< 0.040 m)\n",
                maximumUnvisitedSeamStepMeters);
    if (!(maximumUnvisitedSeamStepMeters < 0.04)) {
        std::fprintf(stderr, "[local-flow-test] Unvisited +-64 m apron still has a sharp seam cliff (%.4f m)!\n",
                     maximumUnvisitedSeamStepMeters);
        return false;
    }

    // Under Balik B1's SummarizeSurfaceLid radiative skin equilibrium, a flat Year-0 magma ocean initializes with a
    // physically uniform chilled radiative skin (staying below bulk magma temperature while 1T == 4T bitwise), whereas
    // the published horizon-unified magma-crust overlay preserves > 600 K dark-raft vs incandescent-rift contrast.
    return threadDeterminism.bitwiseIdentical && std::isfinite(minimumSkinThirty) && std::isfinite(maximumSkinThirty) &&
           minimumSkinThirty > 300.0 && maximumSkinThirty < hottestTemperatureKelvin &&
           std::isfinite(minimumSkinSixty) && std::isfinite(maximumSkinSixty) && minimumSkinSixty > 300.0 &&
           maximumSkinSixty < hottestTemperatureKelvin && (overlayMaxSixty - overlayMinSixty > 600.0) &&
           (overlayStdSixty > 150.0);
}

bool checkAsynchronousCatchUpWorkerBitwiseParityAndCancellation(
    const std::shared_ptr<const planetRun::Snapshot>& snapshot, core::WorkQueue& workQueue) {
    if (!snapshot) {
        return false;
    }
    const auto& grid = *snapshot->sample->matter->grid;
    const auto& fields = *snapshot->sample->matter->fields;
    std::uint32_t hottestColumn = 0U;
    double hottestTemperatureKelvin = -1.0;
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        const double temperature =
            snapshot->material[world::surfaceCellIndex(column, fields.radialLayerCount)].temperatureKelvin;
        if (temperature > hottestTemperatureKelvin) {
            hottestTemperatureKelvin = temperature;
            hottestColumn = column;
        }
    }
    const auto& hottestDirection = grid.cellDirections[hottestColumn];
    const glm::dvec3 site{hottestDirection.coordinateX, hottestDirection.coordinateY, hottestDirection.coordinateZ};
    const double radiusMeters = snapshot->reference.meanSurfaceRadiusMeters;
    const std::uint64_t matterRevision = snapshot->sample->matter->fields->revision;
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalLocalTangentFrame(site, eastAxis, southAxis);

    // Build synchronous reference tile at sessionElapsedSeconds = 30.0 s.
    const glm::dvec3 targetDirection = glm::normalize(site + eastAxis * (384.0 / radiusMeters));
    const WorldSurfaceFlowTileKey targetKey =
        quantizeWorldSurfaceFlowTileKey(snapshot->runIdentity, matterRevision, targetDirection, radiusMeters);
    PersistentSurfaceFlowStore synchronousStore{};
    static_cast<void>(
        synchronizePersistentSurfaceFlowStoreSession(synchronousStore, snapshot->runIdentity, matterRevision));
    auto synchronousTile =
        selectOrAcquirePersistentSurfaceFlowTile(synchronousStore, *snapshot, targetDirection, 30.0, false, &workQueue);
    if (!synchronousTile) {
        return false;
    }

    // Exercise rapid request/cancellation bursts on the background worker, then await targetKey and verify bitwise
    // parity.
    SurfaceFlowTileCatchUpWorker worker{};
    double maximumRequestMilliseconds = 0.0;
    for (int burstIndex = 1; burstIndex <= 6; ++burstIndex) {
        const glm::dvec3 burstDirection =
            glm::normalize(site + eastAxis * ((128.0 * static_cast<double>(burstIndex + 4)) / radiusMeters));
        const WorldSurfaceFlowTileKey burstKey =
            quantizeWorldSurfaceFlowTileKey(snapshot->runIdentity, matterRevision, burstDirection, radiusMeters);
        const auto start = std::chrono::steady_clock::now();
        worker.requestCatchUp(snapshot, burstKey, std::nullopt, 60.0);
        const double elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        maximumRequestMilliseconds = std::max(maximumRequestMilliseconds, elapsedMilliseconds);
    }
    worker.cancel();

    const auto dispatchStart = std::chrono::steady_clock::now();
    worker.requestCatchUp(snapshot, targetKey, std::nullopt, 30.0);
    const double dispatchMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - dispatchStart).count();

    std::optional<CompletedSurfaceFlowDomainCatchUp> completed{};
    const auto waitDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
    while (std::chrono::steady_clock::now() < waitDeadline) {
        completed = worker.takeCompletedCatchUp();
        if (completed) {
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    if (!completed || completed->tileKey != targetKey) {
        std::fprintf(stderr, "[local-flow-test] Asynchronous catch-up worker timed out or returned wrong tile!\n");
        return false;
    }

    PersistentSurfaceFlowStore asynchronousStore{};
    static_cast<void>(
        synchronizePersistentSurfaceFlowStoreSession(asynchronousStore, snapshot->runIdentity, matterRevision));
    asynchronousStore.sessionElapsedSeconds = 30.0;
    auto asynchronousTile =
        commitPreparedPersistentSurfaceFlowDomain(asynchronousStore, std::move(completed->domain), &workQueue);
    if (!asynchronousTile) {
        return false;
    }
    const PatchComparison asynchronousVersusSynchronous = comparePatches(**synchronousTile, **asynchronousTile);

    // Verify immediate destruction while an active 180 s job is running completes cleanly with zero hang or race.
    {
        SurfaceFlowTileCatchUpWorker teardownWorker{};
        const glm::dvec3 otherDirection = glm::normalize(site + southAxis * (512.0 / radiusMeters));
        const WorldSurfaceFlowTileKey otherKey =
            quantizeWorldSurfaceFlowTileKey(snapshot->runIdentity, matterRevision, otherDirection, radiusMeters);
        teardownWorker.requestCatchUp(snapshot, otherKey, std::nullopt, 180.0);
        std::this_thread::sleep_for(std::chrono::milliseconds(15));
    }

    std::printf("  [async-catchup-worker] burstMaxDispatch=%.3f ms targetDispatch=%.3f ms dH=%.6f m bitwise=%d\n",
                maximumRequestMilliseconds, dispatchMilliseconds,
                asynchronousVersusSynchronous.maximumSurfaceDifferenceMeters,
                asynchronousVersusSynchronous.bitwiseIdentical ? 1 : 0);
    return asynchronousVersusSynchronous.bitwiseIdentical &&
           asynchronousVersusSynchronous.maximumSurfaceDifferenceMeters == 0.0 && dispatchMilliseconds < 2.0 &&
           maximumRequestMilliseconds < 5.0;
}

bool checkOneMillionYearPercolationGateAndAtlasLandingParity(core::WorkQueue& workQueue) {
    planetRun::PlanetRun planet;
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 4U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 1U;
    configuration.mixingAmplitude = 0.05;
    if (!planet.start(configuration)) {
        return false;
    }
    planetRun::Status status{};
    for (int wait = 0; wait < 2400; ++wait) {
        status = planet.read();
        if (status.phase == planetRun::Phase::paused && status.snapshot != nullptr) {
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    if (!status.snapshot || !status.snapshot->sample || !status.snapshot->sample->matter) {
        std::fprintf(stderr, "[local-flow-test] 1 Myr Seed 42 planet failed to finish!\n");
        return false;
    }
    const auto& snapshot = *status.snapshot;
    const auto& matter = *snapshot.sample->matter;
    const auto& grid = *matter.grid;
    const auto& fields = *matter.fields;
    const std::vector<double> zeroTidal(grid.totalCellCount, 0.0);
    const auto laws = simulation::thermodynamics::defaultComponentLaws();
    const auto globalAssembly = simulation::surfaceFlow::buildPlanetSurfaceFlowAssembly(
        fields, snapshot.material, zeroTidal, laws, simulation::surfaceFlow::PlanetSurfaceFlowConfiguration{});
    if (!globalAssembly) {
        return false;
    }

    std::size_t globalZeroMobileCount = 0U;
    std::size_t localPercolationDisagreementCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < grid.totalCellCount; ++columnIndex) {
        const double globalMobileDepth = globalAssembly->state.cells[columnIndex].mobileDepthMeters;
        const auto localColumn = readAuthoritativeFlowColumnData(snapshot, columnIndex);
        if (globalMobileDepth == 0.0) {
            ++globalZeroMobileCount;
            if (localColumn.availableLiquidDepthMeters > 0.0) {
                ++localPercolationDisagreementCount;
            }
        }
    }

    const auto catalog = planetPointOfInterest::extractPlanetPointsOfInterest(snapshot);
    const auto planetaryRelief = surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (!planetaryRelief) {
        return false;
    }
    PersistentSurfaceFlowStore store{};
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const auto speciesLookup = simulation::crustalSurface::buildSpeciesPropertyLookup(laws);
    std::size_t volcanoCount = 0U;
    std::size_t activeFlowSiteCount = 0U;
    std::size_t coldSolidRockSiteCount = 0U;
    std::size_t activeFlowOnColdRockCount = 0U;
    std::size_t totalSubPercolationWetCellCount = 0U;
    double maximumColdLandingDifferenceMeters = 0.0;
    double maximumMoltenLandingDifferenceMeters = 0.0;
    for (const auto& pointOfInterest : catalog.pointsOfInterest) {
        const bool isVolcano = pointOfInterest.category == planetPointOfInterest::PointOfInterestCategory::Volcano;
        if (!isVolcano && coldSolidRockSiteCount >= 12U) {
            continue;
        }
        const glm::dvec3 site = glm::normalize(glm::dvec3{pointOfInterest.unitDirection.coordinateX,
                                                          pointOfInterest.unitDirection.coordinateY,
                                                          pointOfInterest.unitDirection.coordinateZ});
        std::uint32_t probeHint = surfaceExplorer::invalidDelaunayTriangleHint;
        const auto planetarySample = surfaceExplorer::sampleSurfaceReliefWithHint(*planetaryRelief, site, probeHint);
        const std::uint32_t nearestCrustalCell = (planetaryRelief->planetaryCells && snapshot.crustalSurface &&
                                                  pointOfInterest.columnIndex < snapshot.crustalSurface->cellCount)
                                                     ? pointOfInterest.columnIndex
                                                     : 0U;
        const auto meltingWindow = regionalCrustCascade::readSurfaceCapMeltingWindowKelvin(
            snapshot.crustalSurface.get(), speciesLookup, nearestCrustalCell);
        const bool isColdSolidRockSite =
            static_cast<double>(planetarySample.surfaceTemperatureKelvin) < meltingWindow.solidusKelvin;
        if (!isVolcano && !isColdSolidRockSite) {
            continue;
        }

        auto tile = selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, site, 0.0, false, &workQueue);
        if (!tile) {
            return false;
        }
        std::size_t tileSubPercolationWetCells = 0U;
        for (const auto& cell : (*tile)->state.cells) {
            if (cell.mobileDepthMeters > 0.0 && (cell.liquidMassFraction <= cell.meltPercolationThreshold ||
                                                 cell.temperatureKelvin < cell.solidusTemperatureKelvin)) {
                ++tileSubPercolationWetCells;
            }
        }
        totalSubPercolationWetCellCount += tileSubPercolationWetCells;

        const auto attachedRelief = surfaceExplorer::attachLocalSurfaceFlowSnapshot(planetaryRelief, (*tile)->snapshot);
        auto planetaryExplorer = surfaceExplorer::placeSurfaceExplorer(site);
        auto attachedExplorer = surfaceExplorer::placeSurfaceExplorer(site);
        surfaceExplorer::settleSurfaceLanding(planetaryExplorer, radiusMeters, *planetaryRelief);
        surfaceExplorer::settleSurfaceLanding(attachedExplorer, radiusMeters, *attachedRelief);
        const double planetaryElevation = surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
            planetaryExplorer, radiusMeters, planetaryRelief.get());
        const double attachedElevation = surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
            attachedExplorer, radiusMeters, attachedRelief.get());
        const double landingDifferenceMeters = std::abs(attachedElevation - planetaryElevation);

        if (isVolcano) {
            ++volcanoCount;
        }
        if (isColdSolidRockSite) {
            ++coldSolidRockSiteCount;
            if ((*tile)->hasActiveMobileFlow) {
                ++activeFlowOnColdRockCount;
            }
            maximumColdLandingDifferenceMeters = std::max(maximumColdLandingDifferenceMeters, landingDifferenceMeters);
        } else {
            if ((*tile)->hasActiveMobileFlow) {
                ++activeFlowSiteCount;
            }
            maximumMoltenLandingDifferenceMeters =
                std::max(maximumMoltenLandingDifferenceMeters, landingDifferenceMeters);
        }
    }

    std::printf("  [reaudit-4F 1Myr percolation-gate] globalZero=%zu/%u localDisagreements=%zu subPercWet=%zu "
                "volcanoes=%zu activeMolten=%zu moltenMaxLandingDiff=%.6f m coldRock=%zu "
                "activeCold=%zu coldMaxLandingDiff=%.6f m\n",
                globalZeroMobileCount, grid.totalCellCount, localPercolationDisagreementCount,
                totalSubPercolationWetCellCount, volcanoCount, activeFlowSiteCount,
                maximumMoltenLandingDifferenceMeters, coldSolidRockSiteCount, activeFlowOnColdRockCount,
                maximumColdLandingDifferenceMeters);
    // Global mantle columns below percolation threshold must never leak mobile depth; every wet cell on active
    // Stage B/C volcanic calderas must strictly satisfy T >= solidus and liquidMassFraction > percolation threshold;
    // cold sub-solidus sites must stay completely dry with exact 0.000000 m landing parity; active molten lava lakes
    // remain bounded within the 4G-6b1-v2 basalt crust raft relief (<= 0.50 m).
    return localPercolationDisagreementCount == 0U && totalSubPercolationWetCellCount == 0U && volcanoCount > 0U &&
           coldSolidRockSiteCount > 0U && activeFlowOnColdRockCount == 0U &&
           maximumColdLandingDifferenceMeters == 0.0 && maximumMoltenLandingDifferenceMeters <= 0.50;
}

bool checkCanonicalFixedTimeAxisFrameRateInvariance(const planetRun::Snapshot& snapshot, core::WorkQueue& workQueue) {
    const auto& grid = *snapshot.sample->matter->grid;
    const auto& fields = *snapshot.sample->matter->fields;
    std::uint32_t hottestColumn = 0U;
    double hottestTemperatureKelvin = -1.0;
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        const double temperature =
            snapshot.material[world::surfaceCellIndex(column, fields.radialLayerCount)].temperatureKelvin;
        if (temperature > hottestTemperatureKelvin) {
            hottestTemperatureKelvin = temperature;
            hottestColumn = column;
        }
    }
    const auto& hottestDirection = grid.cellDirections[hottestColumn];
    const glm::dvec3 siteA{hottestDirection.coordinateX, hottestDirection.coordinateY, hottestDirection.coordinateZ};
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    glm::dvec3 eastAxis{};
    glm::dvec3 southAxis{};
    buildCanonicalLocalTangentFrame(siteA, eastAxis, southAxis);
    const glm::dvec3 siteB = glm::normalize(siteA + eastAxis * (400.0 / radiusMeters));
    const auto initialClock = snapshot.sample->time.elapsedSeconds.toSimulationClock();

    const auto runBranch = [&](bool visitTileB, const std::vector<double>& frameDeltasSeconds,
                               LocalSurfaceFlowPatch& finalPatchOut) -> bool {
        PersistentSurfaceFlowStore store{};
        if (!selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, siteA, 0.0, false, &workQueue)) {
            return false;
        }
        if (visitTileB && !selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, siteB, 0.0, false, &workQueue)) {
            return false;
        }
        for (const double frameDelta : frameDeltasSeconds) {
            const auto clock = simulation::time::advanceSimulationClock(initialClock, store.sessionElapsedSeconds);
            if (!stepActivePersistentSurfaceFlowTile(store, clock, frameDelta, &workQueue)) {
                return false;
            }
        }
        auto tileA = selectOrAcquirePersistentSurfaceFlowTile(store, snapshot, siteA, store.sessionElapsedSeconds,
                                                              false, &workQueue);
        if (!tileA) {
            return false;
        }
        finalPatchOut = **tileA;
        return true;
    };

    const std::vector<double> twentyHertzSchedule(40U, 0.05);
    const std::vector<double> fortyHertzSchedule(80U, 0.025);
    const std::vector<double> sixtyHertzSchedule(120U, 1.0 / 60.0);
    std::vector<double> irregularSchedule;
    irregularSchedule.reserve(100U);
    constexpr std::array<double, 5> irregularCycle{0.011, 0.019, 0.027, 0.013, 0.030};
    for (int cycle = 0; cycle < 20; ++cycle) {
        irregularSchedule.insert(irregularSchedule.end(), irregularCycle.begin(), irregularCycle.end());
    }

    struct ScheduleCase {
        const char* label;
        const std::vector<double>* deltas;
    };

    const std::array<ScheduleCase, 4> schedules{{
        {"0.05s", &twentyHertzSchedule},
        {"0.025s", &fortyHertzSchedule},
        {"1/60s", &sixtyHertzSchedule},
        {"irregular", &irregularSchedule},
    }};

    LocalSurfaceFlowPatch canonicalReferencePatch{};
    bool allPassed = true;
    for (std::size_t caseIndex = 0U; caseIndex < schedules.size(); ++caseIndex) {
        LocalSurfaceFlowPatch directPatch{};
        LocalSurfaceFlowPatch returnPatch{};
        if (!runBranch(false, *schedules[caseIndex].deltas, directPatch) ||
            !runBranch(true, *schedules[caseIndex].deltas, returnPatch)) {
            return false;
        }
        const PatchComparison directVersusReturn = comparePatches(directPatch, returnPatch);
        const double radiationDifferenceJoules = std::abs(directPatch.cumulativeLedger.radiatedEnergyJoules -
                                                          returnPatch.cumulativeLedger.radiatedEnergyJoules);
        if (caseIndex == 0U) {
            canonicalReferencePatch = directPatch;
        }
        const PatchComparison crossRateComparison = comparePatches(canonicalReferencePatch, directPatch);
        std::printf("  [canonical-time-axis %-9s] ticks=%llu dH=%.6f mm dRad=%.3e J bitwise=%d crossRateBitwise=%d\n",
                    schedules[caseIndex].label, static_cast<unsigned long long>(directPatch.completedCanonicalSubsteps),
                    directVersusReturn.maximumSurfaceDifferenceMeters * 1000.0, radiationDifferenceJoules,
                    directVersusReturn.bitwiseIdentical ? 1 : 0, crossRateComparison.bitwiseIdentical ? 1 : 0);
        allPassed &= (directPatch.completedCanonicalSubsteps == 40U) && directVersusReturn.bitwiseIdentical &&
                     (directVersusReturn.maximumSurfaceDifferenceMeters == 0.0) && (radiationDifferenceJoules == 0.0) &&
                     crossRateComparison.bitwiseIdentical;
    }
    return allPassed;
}

bool checkAllPhase4E1AuditReproductions() {
    auto auditFixture = buildPlanetFixture(42U, 4U, 8U, 2400.0, 0.05, 420U);
    if (!auditFixture || !auditFixture->snapshot) {
        return false;
    }
    core::WorkQueue workQueue(4U);
    return checkAuditSingleOwnerSeamAndNoTimeSkip(*auditFixture->snapshot, workQueue) &&
           checkAuditHotCacheEvictionPreservesState(*auditFixture->snapshot, workQueue) &&
           checkAuditMultiBatchCatchUpPastThirtySeconds(*auditFixture->snapshot, workQueue) &&
           checkReauditCameraPathInvarianceAndLedgerAccounting(workQueue) &&
           checkPhysicalLaplaceTidesCoriolisAndBaroclinicDriving() &&
           checkRadiativeMagmaSkinPhysicsAndEnergyConservation(*auditFixture->snapshot, workQueue) &&
           checkAsynchronousCatchUpWorkerBitwiseParityAndCancellation(auditFixture->snapshot, workQueue) &&
           checkCanonicalFixedTimeAxisFrameRateInvariance(*auditFixture->snapshot, workQueue) &&
           checkOneMillionYearPercolationGateAndAtlasLandingParity(workQueue);
}

bool checkAuthoritativePendingMobileFluidIngestion() {
    // P0-18: Verify surface-flow-patch directly ingests authoritative CrustalSurfaceState::pendingMobileSurfaceFluid
    // at its TRUE surface lava temperature & basalt EOS properties (never jacked up to deep L=5 mantle temperature).
    planetRun::PlanetRun run{};
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 3U;
    configuration.stepCount = 10U;
    configuration.targetStep = 0U;
    configuration.mixingAmplitude = 0.0;
    if (!run.start(configuration)) {
        return false;
    }
    planetRun::Status status{};
    for (int attempt = 0; attempt < 2000; ++attempt) {
        status = run.read();
        if (status.phase == planetRun::Phase::paused && status.snapshot != nullptr) {
            break;
        }
        if (status.phase == planetRun::Phase::failed) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    if (!status.snapshot || !status.snapshot->crustalSurface || !status.snapshot->sample ||
        !status.snapshot->sample->matter || !status.snapshot->sample->matter->grid) {
        return false;
    }

    auto modifiedSnapshot = std::make_shared<planetRun::Snapshot>(*status.snapshot);
    auto modifiedCrustal =
        std::make_shared<simulation::crustalSurface::CrustalSurfaceState>(*status.snapshot->crustalSurface);
    // Test specifically that a hotter deep mantle cell (1950 K, solid/locked) does NOT override 1480 K basalt lava!
    const auto hierarchy =
        simulation::sphericalMultigrid::acquireSphericalGridHierarchy(modifiedCrustal->subdivisionLevel);
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        return false;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t targetCell = surfaceGrid.totalCellCount / 7U;
    const auto& targetDirCore = surfaceGrid.cellDirections[targetCell];
    const glm::dvec3 targetDirection =
        glm::normalize(glm::dvec3{targetDirCore.coordinateX, targetDirCore.coordinateY, targetDirCore.coordinateZ});

    // Make elevation flat/uniform so regional cascade is inactive and pendingMobileSurfaceFluid is read directly!
    std::fill(modifiedCrustal->surfaceElevationMeters.begin(), modifiedCrustal->surfaceElevationMeters.end(), 0.0f);
    std::fill(modifiedCrustal->surfaceSkinTemperatureKelvin.begin(),
              modifiedCrustal->surfaceSkinTemperatureKelvin.end(), 300.0f);
    std::fill(modifiedCrustal->emplacedSurfaceFluidThicknessMeters.begin(),
              modifiedCrustal->emplacedSurfaceFluidThicknessMeters.end(), 0.0f);
    std::fill(modifiedCrustal->surfaceFluidHeatFluxWattsPerSquareMeter.begin(),
              modifiedCrustal->surfaceFluidHeatFluxWattsPerSquareMeter.end(), 0.0f);
    modifiedCrustal->impactCatalog.macroCraters.clear();
    std::fill(modifiedCrustal->impactCatalog.cellImpactFluencePerSquareKilometer.begin(),
              modifiedCrustal->impactCatalog.cellImpactFluencePerSquareKilometer.end(), 0.0f);
    modifiedCrustal->revision += 77U;
    modifiedCrustal->pendingMobileSurfaceFluid.cells.clear();
    modifiedCrustal->pendingMobileSurfaceFluid.speciesEntryOffsets.clear();
    modifiedCrustal->pendingMobileSurfaceFluid.speciesEntries.clear();
    modifiedCrustal->pendingMobileSurfaceFluid.cells.push_back(
        simulation::crustalSurface::PendingMobileSurfaceFluidCell{
            .cellIndex = targetCell,
            .thicknessMeters = 3.2,
            .temperatureKelvin = 1480.0,
            .sourceTemperatureKelvin = 1520.0,
            .remainingSpreadDurationSeconds = 1200.0,
            .solidusTemperatureKelvin = 1320.0,
            .liquidusTemperatureKelvin = 1580.0,
            .lockupCrystalFraction = 0.55,
            .fluidDensityKilogramsPerCubicMeter = 2850.0,
            .naturalLogLiquidViscosityPascalSeconds = std::log(120.0),
            .specificHeatCapacityJoulesPerKilogramKelvin = 1220.0,
            .latentHeatOfFusionJoulesPerKilogram = 4.0e5,
            .thermalEmissivity = 0.91,
        });
    modifiedCrustal->pendingMobileSurfaceFluid.speciesEntryOffsets = {0U, 1U};
    modifiedCrustal->pendingMobileSurfaceFluid.speciesEntries = {
        simulation::crustalSurface::PendingMobileSurfaceFluidSpeciesEntry{
            .speciesKey = static_cast<std::uint8_t>(simulation::thermodynamics::basaltComponent),
            .thicknessMeters = 3.2,
        }};

    // Deliberately raise the coarse L=5 mantle cell temperature to 1950 K (while keeping it solid/locked) to prove
    // surface-flow-patch NEVER jacks erupted surface lava up to deep mantle temperature via max(T_mantle, T_skin)!
    planetRun::MaterialColumn::States modifiedMaterialStates(modifiedSnapshot->material.begin(),
                                                             modifiedSnapshot->material.end());
    for (auto& materialCell : modifiedMaterialStates) {
        materialCell.temperatureKelvin = 1950.0;
        for (auto& component : materialCell.components) {
            component.solidMassKilograms += component.liquidMassKilograms;
            component.liquidMassKilograms = 0.0;
            component.solidVolumeCubicMeters += component.liquidVolumeCubicMeters;
            component.liquidVolumeCubicMeters = 0.0;
        }
    }
    modifiedSnapshot->material =
        planetRun::MaterialColumn(status.snapshot->sample->matter->fields, std::move(modifiedMaterialStates));
    modifiedSnapshot->crustalSurface = modifiedCrustal;
    auto modifiedContinuation = status.snapshot->sample->continuation;
    modifiedContinuation.crustalSurface = modifiedCrustal;
    modifiedSnapshot->sample =
        std::make_shared<const planetRun::PlanetSampleStore::Sample>(planetRun::PlanetSampleStore::Sample{
            status.snapshot->sample->matter, status.snapshot->sample->time, std::move(modifiedContinuation)});

    LocalSurfaceFlowPatch pendingPatch{};
    const auto clock = modifiedSnapshot->sample->time.elapsedSeconds.toSimulationClock();
    initializeLocalSurfaceFlowPatch(pendingPatch, *modifiedSnapshot, targetDirection, clock);
    if (!pendingPatch.hasActiveMobileFlow || pendingPatch.state.cells.empty()) {
        std::fprintf(stderr, "  [p0-18-pending-fluid] Patch failed to activate from pendingMobileSurfaceFluid!\n");
        return false;
    }

    const std::size_t centerIndex =
        static_cast<std::size_t>(pendingPatch.gridSideCells / 2U) * pendingPatch.gridSideCells +
        (pendingPatch.gridSideCells / 2U);
    const auto& centerCell = pendingPatch.state.cells[centerIndex];
    const bool depthMatches = std::abs(centerCell.mobileDepthMeters - 3.2) < 0.05;
    const bool temperatureMatches = std::abs(centerCell.temperatureKelvin - 1480.0) < 5.0;
    const bool densityMatches = std::abs(centerCell.densityKilogramsPerCubicMeter - 2850.0) < 5.0;
    const bool viscosityMatches = std::abs(centerCell.liquidViscosityPascalSeconds - 120.0) < 5.0;
    std::printf("  [p0-18-pending-fluid] active=%d depth=%.3f m T=%.1f K (mantle=1950 K) rho=%.1f eta=%.1f\n",
                pendingPatch.hasActiveMobileFlow ? 1 : 0, centerCell.mobileDepthMeters, centerCell.temperatureKelvin,
                centerCell.densityKilogramsPerCubicMeter, centerCell.liquidViscosityPascalSeconds);
    return depthMatches && temperatureMatches && densityMatches && viscosityMatches;
}

bool checkAmbientQuiescentSkinTemperatureWarmingContinuity() {
    surfaceExplorer::LocalSurfaceFlowSnapshot snapshot{};
    snapshot.ambientSkinReferenceInitialKelvin = 880.0;
    snapshot.ambientSkinTemperatureKelvin = 1000.0;
    snapshot.ambientSkinReferenceBulkKelvin = 2040.0;
    snapshot.ambientSkinSolidusKelvin = 1320.0;
    snapshot.ambientSkinLiquidusKelvin = 1580.0;

    float previousTemperatureKelvin = surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(snapshot, 800.0f);
    double maximumStepJumpKelvin = 0.0;
    bool strictlyNonDecreasing = true;
    for (int temperature = 801; temperature <= 2200; ++temperature) {
        const float currentTemperatureKelvin =
            surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(snapshot, static_cast<float>(temperature));
        const double stepDeltaKelvin =
            static_cast<double>(currentTemperatureKelvin) - static_cast<double>(previousTemperatureKelvin);
        if (stepDeltaKelvin < -1.0e-4) {
            strictlyNonDecreasing = false;
        }
        maximumStepJumpKelvin = std::max(maximumStepJumpKelvin, std::abs(stepDeltaKelvin));
        previousTemperatureKelvin = currentTemperatureKelvin;
    }
    const float atReferenceKelvin = surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(snapshot, 880.0f);
    const float atThousandKelvin = surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(snapshot, 1000.0f);
    const float atThousandOneKelvin = surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(snapshot, 1001.0f);

    // Sweep ambientSkinTemperatureKelvin across referenceTemperatureKelvin (879..881 K in fine 0.01 K steps plus
    // 880.0 -> 880.000001 K and broad 600..2200 K range) at T_static = 1200 K, 880 K, and 2200 K to verify two-axis
    // C0 continuity and strict monotonicity in BOTH static temperature and ambient temperature.
    bool ambientAxisMonotone = true;
    double maximumAmbientCrossReferenceJumpKelvin = 0.0;
    double maximumAmbientFineStepJumpKelvin = 0.0;
    for (const float staticProbeKelvin : {880.0f, 1200.0f, 2200.0f}) {
        auto ambientProbeSnapshot = snapshot;
        ambientProbeSnapshot.ambientSkinTemperatureKelvin = 880.0;
        const float belowOrAtReference =
            surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(ambientProbeSnapshot, staticProbeKelvin);
        ambientProbeSnapshot.ambientSkinTemperatureKelvin = 880.000001;
        const float justAboveReference =
            surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(ambientProbeSnapshot, staticProbeKelvin);
        maximumAmbientCrossReferenceJumpKelvin =
            std::max(maximumAmbientCrossReferenceJumpKelvin,
                     std::abs(static_cast<double>(justAboveReference) - static_cast<double>(belowOrAtReference)));
        if (static_cast<double>(justAboveReference) - static_cast<double>(belowOrAtReference) < -1.0e-4) {
            ambientAxisMonotone = false;
        }

        ambientProbeSnapshot.ambientSkinTemperatureKelvin = 879.0;
        float previousAmbientResult =
            surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(ambientProbeSnapshot, staticProbeKelvin);
        for (int stepIndex = 1; stepIndex <= 200; ++stepIndex) {
            ambientProbeSnapshot.ambientSkinTemperatureKelvin = 879.0 + 0.01 * static_cast<double>(stepIndex);
            const float currentAmbientResult =
                surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(ambientProbeSnapshot, staticProbeKelvin);
            const double deltaKelvin =
                static_cast<double>(currentAmbientResult) - static_cast<double>(previousAmbientResult);
            if (deltaKelvin < -1.0e-4) {
                ambientAxisMonotone = false;
            }
            maximumAmbientFineStepJumpKelvin = std::max(maximumAmbientFineStepJumpKelvin, std::abs(deltaKelvin));
            previousAmbientResult = currentAmbientResult;
        }

        ambientProbeSnapshot.ambientSkinTemperatureKelvin = 600.0;
        previousAmbientResult =
            surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(ambientProbeSnapshot, staticProbeKelvin);
        for (int ambientKelvin = 601; ambientKelvin <= 2200; ++ambientKelvin) {
            ambientProbeSnapshot.ambientSkinTemperatureKelvin = static_cast<double>(ambientKelvin);
            const float currentAmbientResult =
                surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(ambientProbeSnapshot, staticProbeKelvin);
            const double deltaKelvin =
                static_cast<double>(currentAmbientResult) - static_cast<double>(previousAmbientResult);
            if (deltaKelvin < -1.0e-4) {
                ambientAxisMonotone = false;
            }
            previousAmbientResult = currentAmbientResult;
        }
    }

    std::printf("  [ambient-skin-warming] f(880)=%.2f f(1000)=%.2f f(1001)=%.2f maxStep=%.3f K monotone=%d | "
                "ambientCrossRefJump=%.3e K fineStepMax=%.4f K ambientMonotone=%d\n",
                atReferenceKelvin, atThousandKelvin, atThousandOneKelvin, maximumStepJumpKelvin,
                strictlyNonDecreasing ? 1 : 0, maximumAmbientCrossReferenceJumpKelvin, maximumAmbientFineStepJumpKelvin,
                ambientAxisMonotone ? 1 : 0);
    return strictlyNonDecreasing && maximumStepJumpKelvin < 10.0 && std::abs(atReferenceKelvin - 1000.0f) < 1.0e-3f &&
           std::abs(atThousandKelvin - 1000.0f) < 1.0e-3f && std::abs(atThousandOneKelvin - 1001.0f) < 1.0e-3f &&
           ambientAxisMonotone && maximumAmbientCrossReferenceJumpKelvin < 1.0e-3 &&
           maximumAmbientFineStepJumpKelvin < 0.05;
}

} // namespace

bool checkLocalSurfaceFlowPatch() {
    return checkZeroForcingQuiescentPatch() && checkTidalDrivingSubstrateAndMultiSubstepLedger() &&
           checkZeroVisualToPhysicsContamination() && checkSmallHotSpotDetectionAndInvalidGravityRejection() &&
           checkCameraIndependentPersistentWorldTiles() && checkAllPhase4E1AuditReproductions() &&
           checkCoupledFluidDomainsAndPersistence() && checkAuthoritativePendingMobileFluidIngestion() &&
           checkAmbientQuiescentSkinTemperatureWarmingContinuity();
}

} // namespace derivean::engine::test
