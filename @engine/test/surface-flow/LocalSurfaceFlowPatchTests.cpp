#include "surface-flow/LocalSurfaceFlowPatchTests.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "tectonic-relief/fn/BuildTectonicReliefDescriptors.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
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
    const double cellArea = patch.cellSpacingMeters * patch.cellSpacingMeters;
    double sum = 0.0;
    for (const auto& cell : patch.state.cells) {
        sum += cell.mobileDepthMeters * cellArea;
    }
    return sum;
}

struct PatchComparison {
    double surfaceRootMeanSquareMeters = 0.0;
    double maximumSurfaceDifferenceMeters = 0.0;
    double mobileVolumeDifferenceCubicMeters = 0.0;
    bool bitwiseIdentical = true;
};

PatchComparison comparePatches(const LocalSurfaceFlowPatch& first, const LocalSurfaceFlowPatch& second) noexcept {
    PatchComparison metrics{};
    if (first.state.cells.size() != second.state.cells.size() ||
        first.state.edgeUnitDischargesSquareMetersPerSecond.size() !=
            second.state.edgeUnitDischargesSquareMetersPerSecond.size()) {
        metrics.bitwiseIdentical = false;
        metrics.surfaceRootMeanSquareMeters = 1.0e9;
        metrics.maximumSurfaceDifferenceMeters = 1.0e9;
        return metrics;
    }
    double squaredSum = 0.0;
    for (std::size_t index = 0U; index < first.state.cells.size(); ++index) {
        const auto& firstCell = first.state.cells[index];
        const auto& secondCell = second.state.cells[index];
        const double firstSurfaceElevation = firstCell.bedElevationMeters + firstCell.mobileDepthMeters;
        const double secondSurfaceElevation = secondCell.bedElevationMeters + secondCell.mobileDepthMeters;
        const double difference = std::abs(firstSurfaceElevation - secondSurfaceElevation);
        squaredSum += difference * difference;
        metrics.maximumSurfaceDifferenceMeters = std::max(metrics.maximumSurfaceDifferenceMeters, difference);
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

bool checkZeroForcingQuiescentPatch() {
    auto fixture = buildPlanetFixture(42U, 2U, 4U, 2600.0, 0.0);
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
    return true;
}

bool checkTidalDrivingSubstrateAndMultiSubstepLedger() {
    auto fixture = buildPlanetFixture(42U, 2U, 4U, 2600.0, 0.0);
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
    auto fixture = buildPlanetFixture(42U, 3U, 4U, 2400.0, 0.05);
    if (!fixture) {
        return false;
    }
    const auto& matter = *fixture->snapshot->sample->matter;
    const auto& grid = *matter.grid;
    const std::uint32_t columns = grid.totalCellCount;
    std::vector<double> elevations(columns, 0.0);
    std::vector<double> irons(columns, 0.1);
    std::vector<double> liquids(columns, 0.0);
    // Construct two distinct visual tectonic reliefs (none vs hot volcanic morphology memory) over the same snapshot.
    simulation::crustalTectonics::PlanetaryMorphologyMemory hotVolcanoMemory{};
    hotVolcanoMemory.revision = 1U;
    hotVolcanoMemory.columns.resize(columns);
    hotVolcanoMemory.edges.resize(grid.edges.size());
    hotVolcanoMemory.columns[0U].cumulativeVolcanicVolumeCubicMeters = 1.0e16;
    hotVolcanoMemory.columns[0U].cumulativeVolcanicDepositMeters = 20'000.0;
    hotVolcanoMemory.columns[0U].volcanicVentDirectionUnit = grid.cellDirections[0U];
    hotVolcanoMemory.columns[0U].volcanicVentTemperatureKelvin = 1'650.0;
    const auto visualReliefA = tectonicRelief::buildPlanetaryTectonicRelief(
        grid, matter.reference.meanSurfaceRadiusMeters, elevations, irons, liquids, nullptr, nullptr);
    const auto visualReliefB = tectonicRelief::buildPlanetaryTectonicRelief(
        grid, matter.reference.meanSurfaceRadiusMeters, elevations, irons, liquids, &hotVolcanoMemory, nullptr);
    if (!visualReliefA || !visualReliefB || visualReliefA->hasActiveRelief || !visualReliefB->hasActiveRelief ||
        !visualReliefB->hasHotVolcanicVents) {
        return false;
    }

    const auto initialClock = fixture->snapshot->sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 site = glm::normalize(glm::dvec3{0.45, 0.65, 0.61});
    LocalSurfaceFlowPatch patchA{};
    LocalSurfaceFlowPatch patchB{};
    initializeLocalSurfaceFlowPatch(patchA, *fixture->snapshot, site, initialClock);
    initializeLocalSurfaceFlowPatch(patchB, *fixture->snapshot, site, initialClock);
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
    auto fixture = buildPlanetFixture(42U, 3U, 4U, 2400.0, 0.05, 101U);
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

    // 4. Deterministic LRU bound and session reset on matterRevision change.
    PersistentSurfaceFlowStore boundedStore{};
    boundedStore.maximumCachedActiveTiles = 3U;
    for (int tileIndex = 0; tileIndex < 5; ++tileIndex) {
        if (!selectOrAcquirePersistentSurfaceFlowTile(boundedStore, snapshot, offsetEast(300.0 * tileIndex), 0.0,
                                                      true)) {
            return false;
        }
    }
    if (boundedStore.tiles.size() != 3U || boundedStore.evictedActiveTileCount != 2U) {
        std::fprintf(stderr, "[local-flow-test] Expected 3 cached active tiles and 2 evictions (got %zu, %llu).\n",
                     boundedStore.tiles.size(), static_cast<unsigned long long>(boundedStore.evictedActiveTileCount));
        return false;
    }
    const bool unchangedSession = synchronizePersistentSurfaceFlowStoreSession(
        boundedStore, snapshot.runIdentity, snapshot.sample->matter->fields->revision);
    const bool newRevisionReset = synchronizePersistentSurfaceFlowStoreSession(
        boundedStore, snapshot.runIdentity, snapshot.sample->matter->fields->revision + 1U);
    if (unchangedSession || !newRevisionReset || !boundedStore.tiles.empty()) {
        std::fprintf(stderr, "[local-flow-test] Store session synchronization failed on revision change.\n");
        return false;
    }
    return true;
}

} // namespace

bool checkLocalSurfaceFlowPatch() {
    return checkZeroForcingQuiescentPatch() && checkTidalDrivingSubstrateAndMultiSubstepLedger() &&
           checkZeroVisualToPhysicsContamination() && checkSmallHotSpotDetectionAndInvalidGravityRejection() &&
           checkCameraIndependentPersistentWorldTiles();
}

} // namespace derivean::engine::test
