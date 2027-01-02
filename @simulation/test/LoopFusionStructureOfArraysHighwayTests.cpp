// Cohesive unit, alignment, bitwise 1T == 4T determinism, and conservation checks for loop-fused 64B-aligned
// structure-of-arrays and Google Highway SIMD kernels (see docs/credits.md: Google Highway).
#include "LoopFusionStructureOfArraysHighwayFixture.hpp"
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-climate/fn/EvaluateAdvectiveMoistureTransport.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"
#include "column-thermal/fn/ThermalRadiativePreScan.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CopyPlanetColumns.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "scratch-memory/schema/CacheLineAlignedAllocator.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace derivean::simulation::test {
namespace {

[[nodiscard]] bool bitwiseEqualDouble(double first, double second) noexcept {
    return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
}

template <typename ElementType> [[nodiscard]] bool isCacheLineAlignedPointer(const ElementType* pointer) noexcept {
    return pointer == nullptr ||
           (reinterpret_cast<std::uintptr_t>(pointer) % scratchMemory::cacheLineAlignmentBytes) == 0U;
}

template <typename ValueType>
[[nodiscard]] bool bitwiseEqualVectors(const std::vector<ValueType>& first,
                                       const std::vector<ValueType>& second) noexcept {
    return first.size() == second.size() &&
           (first.empty() || std::memcmp(first.data(), second.data(), first.size() * sizeof(ValueType)) == 0);
}

void testCacheLineAlignmentContracts(int& failureCount) {
    for (const std::size_t size : {1U, 13U, 1281U, 40962U}) {
        scratchMemory::CacheLineAlignedVector<double> alignedVector(size, 1.0);
        requireSimulationCondition(
            failureCount, isCacheLineAlignedPointer(alignedVector.data()),
            "CacheLineAlignedVector<double> maintains 64-byte alignment across non-aligned sizes");
        scratchMemory::ScopedPooledAlignedVector<double> pooledVector(size);
        requireSimulationCondition(failureCount, isCacheLineAlignedPointer(pooledVector.get().data()),
                                   "ScopedPooledAlignedVector<double> maintains 64-byte alignment");
    }

    columnClimate::SparseVoronoiLinearSystem linearSystem{};
    linearSystem.resize(1281U);
    requireSimulationCondition(failureCount,
                               isCacheLineAlignedPointer(linearSystem.diagonalWeights.data()) &&
                                   isCacheLineAlignedPointer(linearSystem.neighborCounts.data()) &&
                                   isCacheLineAlignedPointer(linearSystem.rightHandSide.data()) &&
                                   isCacheLineAlignedPointer(linearSystem.offDiagonalRows.data()),
                               "SparseVoronoiLinearSystem hot-cold arrays are 64-byte aligned");

    surfaceFlow::SurfaceFlowWorkspace workspace{};
    workspace.cellStructureOfArrays.resize(1281U);
    requireSimulationCondition(
        failureCount,
        isCacheLineAlignedPointer(workspace.cellStructureOfArrays.bedElevationMeters.data()) &&
            isCacheLineAlignedPointer(workspace.cellStructureOfArrays.mobileDepthMeters.data()) &&
            isCacheLineAlignedPointer(workspace.cellStructureOfArrays.densityKilogramsPerCubicMeter.data()) &&
            isCacheLineAlignedPointer(workspace.cellStructureOfArrays.gravityMetersPerSecondSquared.data()),
        "SurfaceFlowCellStructureOfArraysCache hot arrays are 64-byte aligned");
}

void testColumnPassesBitwiseParityAndConservation(int& failureCount, core::WorkQueue& workQueue) {
    auto fixture = detail::buildValidatedHighwayColumnFixture(4U);
    requireSimulationCondition(failureCount, fixture.has_value(), "L4 validated Highway column fixture builds cleanly");
    if (!fixture.has_value()) {
        return;
    }
    auto singleColumns = std::move(*fixture);
    planetColumns::PlanetColumns multiColumns{};
    planetColumns::copyPlanetColumnsInto(singleColumns, multiColumns);
    const std::uint32_t cellCount = singleColumns.columnCount();

    planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(singleColumns, nullptr);
    planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(multiColumns, &workQueue);
    columnStratigraphy::refreshColumnStratigraphyExposedSurfaceRange(singleColumns.stratigraphy, 0U, cellCount);
    columnStratigraphy::refreshColumnStratigraphyExposedSurfaceRange(multiColumns.stratigraphy, 0U, cellCount);
    planetColumns::refreshColumnIsostasyPreservingFlexure(singleColumns, nullptr);
    planetColumns::refreshColumnIsostasyPreservingFlexure(multiColumns, &workQueue);

    requireSimulationCondition(
        failureCount,
        bitwiseEqualVectors(singleColumns.crustalTotalThicknessMeters, multiColumns.crustalTotalThicknessMeters) &&
            bitwiseEqualVectors(singleColumns.crustalThermalResistanceSquareMeterKelvinPerWatt,
                                multiColumns.crustalThermalResistanceSquareMeterKelvinPerWatt) &&
            bitwiseEqualVectors(singleColumns.elevationMeters, multiColumns.elevationMeters),
        "L4 stratigraphy derived refresh and fused isostasy preserve exact 1T == 4T bitwise parity");

    const auto singleBalance = planetColumns::validateAndComputePlanetColumnBalance(singleColumns, nullptr);
    const auto multiBalance = planetColumns::validateAndComputePlanetColumnBalance(multiColumns, &workQueue);
    requireSimulationCondition(failureCount, singleBalance.has_value() && multiBalance.has_value(),
                               "L4 Highway SIMD validator accepts physically valid column fixture");
    if (singleBalance.has_value() && multiBalance.has_value()) {
        const auto& first = *singleBalance;
        const auto& second = *multiBalance;
        const bool balancesMatch =
            bitwiseEqualDouble(first.totalMassKilograms, second.totalMassKilograms) &&
            bitwiseEqualDouble(first.totalInternalEnergyJoules, second.totalInternalEnergyJoules) &&
            bitwiseEqualDouble(first.mantleMassKilograms, second.mantleMassKilograms) &&
            bitwiseEqualDouble(first.basaltMassKilograms, second.basaltMassKilograms) &&
            bitwiseEqualDouble(first.felsicMassKilograms, second.felsicMassKilograms) &&
            bitwiseEqualDouble(first.waterMassKilograms, second.waterMassKilograms) &&
            bitwiseEqualDouble(first.crustInternalEnergyJoules, second.crustInternalEnergyJoules) &&
            bitwiseEqualDouble(first.mantleInternalEnergyJoules, second.mantleInternalEnergyJoules) &&
            bitwiseEqualDouble(first.meanSurfaceTemperatureKelvin, second.meanSurfaceTemperatureKelvin) &&
            bitwiseEqualDouble(first.meanMantleTemperatureKelvin, second.meanMantleTemperatureKelvin) &&
            bitwiseEqualDouble(first.minimumElevationMeters, second.minimumElevationMeters) &&
            bitwiseEqualDouble(first.maximumElevationMeters, second.maximumElevationMeters);
        requireSimulationCondition(failureCount, balancesMatch,
                                   "L4 validateAndComputePlanetColumnBalance preserves exact 1T == 4T bitwise parity");
    }

    const auto singleCooling = planetEvolution::detail::evaluatePlanetCoolingRegimeSummary(singleColumns, nullptr);
    const auto multiCooling = planetEvolution::detail::evaluatePlanetCoolingRegimeSummary(multiColumns, &workQueue);
    const bool coolingMatches =
        bitwiseEqualDouble(singleCooling.coolingTimescales.crustAndMantleLockUpSeconds,
                           multiCooling.coolingTimescales.crustAndMantleLockUpSeconds) &&
        bitwiseEqualDouble(singleCooling.coolingTimescales.silicateRadiativeQuenchSeconds,
                           multiCooling.coolingTimescales.silicateRadiativeQuenchSeconds) &&
        bitwiseEqualDouble(singleCooling.coolingTimescales.meanSurfaceTemperatureKelvin,
                           multiCooling.coolingTimescales.meanSurfaceTemperatureKelvin) &&
        singleCooling.moltenStatus.allZeroCompetence == multiCooling.moltenStatus.allZeroCompetence &&
        singleCooling.moltenStatus.allDeepMolten == multiCooling.moltenStatus.allDeepMolten &&
        singleCooling.moltenStatus.anyHotSilicateSurface == multiCooling.moltenStatus.anyHotSilicateSurface &&
        singleCooling.hasActiveFluidLid == multiCooling.hasActiveFluidLid &&
        singleCooling.requiresThinLidSubwindowing == multiCooling.requiresThinLidSubwindowing &&
        singleCooling.hasActiveAtmospherePath == multiCooling.hasActiveAtmospherePath;
    requireSimulationCondition(failureCount, coolingMatches,
                               "L4 evaluatePlanetCoolingRegimeSummary preserves exact 1T == 4T bitwise parity");

    const auto singleAtmosphere = columnAtmosphere::summarizeGlobalSurfaceColumns(singleColumns, nullptr);
    const auto multiAtmosphere = columnAtmosphere::summarizeGlobalSurfaceColumns(multiColumns, &workQueue);
    const bool atmosphereMatches =
        bitwiseEqualDouble(singleAtmosphere.totalSolidAngle, multiAtmosphere.totalSolidAngle) &&
        bitwiseEqualDouble(singleAtmosphere.totalMantleMassKilograms, multiAtmosphere.totalMantleMassKilograms) &&
        bitwiseEqualDouble(singleAtmosphere.totalCrustEnergyJoules, multiAtmosphere.totalCrustEnergyJoules) &&
        bitwiseEqualDouble(singleAtmosphere.totalCrustHeatCapacityJoulesPerKelvin,
                           multiAtmosphere.totalCrustHeatCapacityJoulesPerKelvin) &&
        bitwiseEqualDouble(singleAtmosphere.meanSurfaceTemperatureKelvin,
                           multiAtmosphere.meanSurfaceTemperatureKelvin) &&
        bitwiseEqualDouble(singleAtmosphere.meanBareBondAlbedo, multiAtmosphere.meanBareBondAlbedo) &&
        bitwiseEqualDouble(singleAtmosphere.meanSurfaceThermalEmissivity,
                           multiAtmosphere.meanSurfaceThermalEmissivity) &&
        bitwiseEqualDouble(singleAtmosphere.continentalAreaFraction, multiAtmosphere.continentalAreaFraction) &&
        bitwiseEqualDouble(singleAtmosphere.continentalBioticWeatheringMultiplier,
                           multiAtmosphere.continentalBioticWeatheringMultiplier);
    requireSimulationCondition(failureCount, atmosphereMatches,
                               "L4 summarizeGlobalSurfaceColumns preserves exact 1T == 4T bitwise parity");

    const auto latitudeFactors = columnThermal::detail::acquireNormalizedLatitudeInsolationFactors(*singleColumns.grid);
    const auto singleThermalScan =
        columnThermal::detail::scanThermalColumnRadiativeInputsDeterministic(singleColumns, *latitudeFactors, nullptr);
    const auto multiThermalScan = columnThermal::detail::scanThermalColumnRadiativeInputsDeterministic(
        multiColumns, *latitudeFactors, &workQueue);
    const bool thermalScanMatches =
        singleThermalScan.thinLidColumnCount == multiThermalScan.thinLidColumnCount &&
        singleThermalScan.activeFluidLidColumnCount == multiThermalScan.activeFluidLidColumnCount &&
        singleThermalScan.hasAnyMoltenSurfaceColumn == multiThermalScan.hasAnyMoltenSurfaceColumn &&
        bitwiseEqualDouble(singleThermalScan.minimumSurfaceTemperatureKelvin,
                           multiThermalScan.minimumSurfaceTemperatureKelvin) &&
        bitwiseEqualDouble(singleThermalScan.maximumSurfaceTemperatureKelvin,
                           multiThermalScan.maximumSurfaceTemperatureKelvin) &&
        bitwiseEqualDouble(singleThermalScan.totalSolidAngle, multiThermalScan.totalSolidAngle) &&
        bitwiseEqualDouble(singleThermalScan.initialWeightedSurfaceTemperature,
                           multiThermalScan.initialWeightedSurfaceTemperature) &&
        bitwiseEqualDouble(singleThermalScan.weightedBareBondAlbedo, multiThermalScan.weightedBareBondAlbedo);
    requireSimulationCondition(
        failureCount, thermalScanMatches,
        "L4 scanThermalColumnRadiativeInputsDeterministic preserves exact 1T == 4T bitwise parity");

    columnClimate::TwoDimensionalSurfaceWindField singleWind{};
    columnClimate::TwoDimensionalSurfaceWindField multiWind{};
    columnClimate::evaluateTwoDimensionalSurfaceWindInto(singleColumns, singleWind, 0.0, nullptr);
    columnClimate::evaluateTwoDimensionalSurfaceWindInto(multiColumns, multiWind, 0.0, &workQueue);
    columnClimate::PlanetaryOceanCirculationField singleOcean{};
    columnClimate::PlanetaryOceanCirculationField multiOcean{};
    columnClimate::evaluatePlanetaryOceanCirculationInto(singleColumns, singleWind, singleOcean, nullptr);
    columnClimate::evaluatePlanetaryOceanCirculationInto(multiColumns, multiWind, multiOcean, &workQueue);

    columnClimate::LateralClimateThermalForcing singleForcing{};
    columnClimate::LateralClimateThermalForcing multiForcing{};
    columnClimate::LateralClimateHeatTransportWorkspace singleWorkspace{};
    columnClimate::LateralClimateHeatTransportWorkspace multiWorkspace{};
    const columnClimate::LateralClimateHeatTransportInputs heatInputs{
        .solarConstantWattsPerSquareMeter = 1361.0,
        .baseGreenhouseBlanketingFactor = 1.6,
        .atmosphericInfraredOpticalDepth = 1.0,
        .atmosphericShortwaveAlbedo = 0.2,
        .meanBareBondAlbedo = singleAtmosphere.meanBareBondAlbedo,
        .globalEffectiveBondAlbedo = 0.3,
        .totalSpatialSurfaceWaterMassKilograms = singleAtmosphere.totalSpatialSurfaceWaterMassKilograms,
        .atmosphereActive = true,
    };
    columnClimate::evaluateLateralClimateHeatTransportInto(singleColumns, singleWind, singleOcean, heatInputs,
                                                           singleForcing, nullptr, &singleWorkspace);
    columnClimate::evaluateLateralClimateHeatTransportInto(multiColumns, multiWind, multiOcean, heatInputs,
                                                           multiForcing, &workQueue, &multiWorkspace);
    requireSimulationCondition(
        failureCount,
        bitwiseEqualVectors(singleForcing.lateralHeatFluxWattsPerSquareMeter,
                            multiForcing.lateralHeatFluxWattsPerSquareMeter) &&
            bitwiseEqualVectors(singleForcing.terrestrialSnowCoverFraction, multiForcing.terrestrialSnowCoverFraction),
        "L4 hot-cold sparse Voronoi climate solver preserves exact 1T == 4T bitwise parity");

    std::vector<double> evaporationFlux(cellCount, 0.0);
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        if (singleColumns.waterMassKilograms[columnIndex] > 0.0) {
            evaporationFlux[columnIndex] = 3.0e-5;
        }
    }
    const auto singleMoisture = columnClimate::evaluateAdvectiveMoistureTransport(
        singleColumns, singleWind, singleColumns.elevationMeters, {}, evaporationFlux, nullptr);
    const auto multiMoisture = columnClimate::evaluateAdvectiveMoistureTransport(
        multiColumns, multiWind, multiColumns.elevationMeters, {}, evaporationFlux, &workQueue);
    requireSimulationCondition(
        failureCount,
        bitwiseEqualVectors(singleMoisture.grossPrecipitationRateKilogramsPerSquareMeterPerSecond,
                            multiMoisture.grossPrecipitationRateKilogramsPerSquareMeterPerSecond) &&
            bitwiseEqualVectors(singleMoisture.columnPrecipitableWaterKilogramsPerSquareMeter,
                                multiMoisture.columnPrecipitableWaterKilogramsPerSquareMeter),
        "L4 fused advective moisture transport preserves exact 1T == 4T bitwise parity");
    requireSimulationNear(failureCount, "L4 advective moisture mass conservation closure",
                          singleMoisture.relativeMassConservationError, 0.0, 1.0e-12, "ratio");
}

void testSurfaceFlowParityAndConservation(int& failureCount, core::WorkQueue& workQueue) {
    const auto gridPointer = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, 6'371'000.0);
    const auto graph = surfaceFlow::buildVoronoiSphereSurfaceFlowGraph(*gridPointer);
    requireSimulationCondition(failureCount, graph.has_value(), "L4 surface-flow graph builds cleanly");
    if (!graph.has_value()) {
        return;
    }

    surfaceFlow::SurfaceFlowState singleState = detail::buildSurfaceFlowHighwayState(*gridPointer, *graph);
    surfaceFlow::SurfaceFlowState multiState = singleState;
    surfaceFlow::SurfaceFlowConfiguration configuration{};
    configuration.enableThermalEvolution = true;
    configuration.enablePhaseExchange = true;
    configuration.enableViscousHeating = true;
    configuration.freeSurfaceImplicitnessTheta = 0.55;

    surfaceFlow::SurfaceFlowWorkspace singleWorkspace{};
    surfaceFlow::SurfaceFlowWorkspace multiWorkspace{};
    const auto singleOutcome =
        surfaceFlow::evolveSurfaceFlow(*graph, singleState, 10.0, configuration, singleWorkspace, {}, nullptr);
    const auto multiOutcome =
        surfaceFlow::evolveSurfaceFlow(*graph, multiState, 10.0, configuration, multiWorkspace, {}, &workQueue);

    requireSimulationCondition(failureCount, singleOutcome.has_value() && multiOutcome.has_value(),
                               "L4 surface-flow fused step succeeds on 1T and 4T");
    if (singleOutcome.has_value() && multiOutcome.has_value()) {
        const bool ledgerMatches =
            bitwiseEqualDouble(singleOutcome->finalTotalVolumeCubicMeters, multiOutcome->finalTotalVolumeCubicMeters) &&
            bitwiseEqualDouble(singleOutcome->boundaryVolumeFluxCubicMeters,
                               multiOutcome->boundaryVolumeFluxCubicMeters) &&
            bitwiseEqualDouble(singleOutcome->viscousDissipationEnergyJoules,
                               multiOutcome->viscousDissipationEnergyJoules) &&
            bitwiseEqualDouble(singleOutcome->radiatedEnergyJoules, multiOutcome->radiatedEnergyJoules) &&
            singleOutcome->linearSolverIterations == multiOutcome->linearSolverIterations;
        requireSimulationCondition(failureCount,
                                   bitwiseEqualVectors(singleState.cells, multiState.cells) &&
                                       bitwiseEqualVectors(singleState.edgeUnitDischargesSquareMetersPerSecond,
                                                           multiState.edgeUnitDischargesSquareMetersPerSecond) &&
                                       ledgerMatches,
                                   "L4 fused structure-of-arrays surface flow preserves exact 1T == 4T bitwise parity");
        requireSimulationNear(failureCount, "L4 surface-flow relative volume conservation error",
                              singleOutcome->relativeVolumeConservationError, 0.0, 1.0e-12, "ratio");
        requireSimulationNear(failureCount, "L4 surface-flow relative mass conservation error",
                              singleOutcome->relativeMassConservationError, 0.0, 1.0e-12, "ratio");
    }
}

void testCoupledDeepTimeAndDayTimeParity(int& failureCount, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42ULL;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = true;
    auto singleInitialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failureCount, singleInitialized.has_value(), "L3 coupled parity planet initializes");
    if (!singleInitialized.has_value()) {
        return;
    }
    auto singleColumns = std::move(*singleInitialized);
    planetColumns::PlanetColumns multiColumns{};
    planetColumns::copyPlanetColumnsInto(singleColumns, multiColumns);

    const std::int64_t deepTimeSeconds = static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear);
    const time::PhysicalInterval deepInterval{.beginSeconds = time::ExactSeconds{0},
                                              .durationSeconds = time::ExactSeconds{deepTimeSeconds}};
    const auto singleDeep = planetEvolution::advancePlanetColumns(singleColumns, deepInterval, {});
    const auto multiDeep = planetEvolution::advancePlanetColumns(multiColumns, deepInterval, {.workQueue = &workQueue});
    requireSimulationCondition(failureCount, singleDeep.has_value() && multiDeep.has_value(),
                               "L3 coupled 5 Myr Deep-Time step passes balance closure on 1T and 4T");
    if (!singleDeep.has_value() || !multiDeep.has_value()) {
        return;
    }

    const time::PhysicalInterval dayInterval{.beginSeconds = time::ExactSeconds{deepTimeSeconds},
                                             .durationSeconds = time::ExactSeconds{900}};
    const auto singleDay = planetEvolution::advancePlanetColumns(singleDeep->columns, dayInterval, {});
    const auto multiDay =
        planetEvolution::advancePlanetColumns(multiDeep->columns, dayInterval, {.workQueue = &workQueue});
    requireSimulationCondition(failureCount, singleDay.has_value() && multiDay.has_value(),
                               "L3 coupled +900 s Day-Time step passes balance closure on 1T and 4T");
    if (!singleDay.has_value() || !multiDay.has_value()) {
        return;
    }
    requireSimulationCondition(
        failureCount,
        bitwiseEqualVectors(singleDay->columns.surfaceTemperatureKelvin, multiDay->columns.surfaceTemperatureKelvin) &&
            bitwiseEqualVectors(singleDay->columns.crustInternalEnergyJoules,
                                multiDay->columns.crustInternalEnergyJoules) &&
            bitwiseEqualVectors(singleDay->columns.elevationMeters, multiDay->columns.elevationMeters),
        "L3 coupled Deep-Time + Day-Time evolution preserves exact 1T == 4T bitwise parity");
}

} // namespace

int runLoopFusionStructureOfArraysHighwayCoreTests() {
    int failureCount = 0;
    core::WorkQueue workQueue(4U);
    testCacheLineAlignmentContracts(failureCount);
    testColumnPassesBitwiseParityAndConservation(failureCount, workQueue);
    testSurfaceFlowParityAndConservation(failureCount, workQueue);
    testCoupledDeepTimeAndDayTimeParity(failureCount, workQueue);
    return failureCount;
}

} // namespace derivean::simulation::test
