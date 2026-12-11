// Cohesive crust-evolution transport & coupled-exchange unit test owner (~616 lines): shares one L=2 fixture to
// validate advection, subduction, arc growth, erosion, spreading, radiogenic budgets, and coupled enthalpy closure.
#pragma once

#include "SecularThermalTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "crust-evolution/fn/EvaluateCrustBoundaries.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/UpdateCrustMassLedger.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"
#include "tectonic-plates/fn/ClassifyPlateBoundaries.hpp"
#include "tectonic-plates/fn/SolvePlateEulerMotion.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::test {

inline void verifyCrustUnitAndTransportEdgeCases(int& failureCount) {
    using namespace crustEvolution;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    const auto unitGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, secularThermal::planetReferenceRadiusMeters);

    auto makeColdThermal = [&](double temperatureKelvin = 1'500.0) {
        std::vector<secularThermal::SecularThermalCellState> thermal(unitGrid->totalCellCount);
        for (auto& cell : thermal) {
            cell.mantlePotentialTemperatureKelvin = temperatureKelvin;
            cell.surfaceTemperatureKelvin = 288.0;
            cell.thermalLithosphereThicknessMeters = 60'000.0;
            cell.mantleDynamicViscosityPascalSeconds = 2.0e21;
        }
        return thermal;
    };

    auto makeTwoHemispherePlates = [&](double angularSpeedRadiansPerSecond,
                                       tectonicPlates::PlateBoundaryKind boundaryKind) {
        tectonicPlates::TectonicPlatePlanetState plates{};
        plates.cells.resize(unitGrid->totalCellCount);
        plates.edges.resize(unitGrid->edges.size());
        plates.activePlateCount = 2U;
        plates.plates = {
            {.plateIdentifier = 1U,
             .eulerPoleAngularVelocityRadiansPerSecond = {angularSpeedRadiansPerSecond, 0.0, 0.0}},
            {.plateIdentifier = 2U,
             .eulerPoleAngularVelocityRadiansPerSecond = {-angularSpeedRadiansPerSecond, 0.0, 0.0}},
        };
        for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
            plates.cells[cellIndex].plateIdentifier = unitGrid->cellDirections[cellIndex].coordinateY >= 0.0 ? 1U : 2U;
        }
        for (std::size_t edgeIndex = 0U; edgeIndex < unitGrid->edges.size(); ++edgeIndex) {
            const auto& edge = unitGrid->edges[edgeIndex];
            const bool crosses =
                plates.cells[edge.firstCellIndex].plateIdentifier != plates.cells[edge.secondCellIndex].plateIdentifier;
            plates.edges[edgeIndex].boundaryKind = crosses ? boundaryKind : tectonicPlates::PlateBoundaryKind::Interior;
            plates.edges[edgeIndex].damage = crosses ? 0.85 : 0.0;
            plates.edges[edgeIndex].yieldStrengthPascals = 35.0e6;
        }
        plates.maximumPlateSpeedMetersPerSecond = std::abs(angularSpeedRadiansPerSecond) * unitGrid->planetRadiusMeters;
        return plates;
    };

    // 1. Non-uniform rotating tracer verifies exact Stokes advection sign & direction (+Y pole rotates +X toward -Z).
    tectonicPlates::TectonicPlatePlanetState rotatingPlate{};
    rotatingPlate.cells.resize(unitGrid->totalCellCount);
    rotatingPlate.edges.resize(unitGrid->edges.size());
    for (auto& cell : rotatingPlate.cells) {
        cell.plateIdentifier = 1U;
    }
    rotatingPlate.activePlateCount = 1U;
    rotatingPlate.plates.push_back(
        {.plateIdentifier = 1U, .eulerPoleAngularVelocityRadiansPerSecond = {0.0, 4.0e-16, 0.0}});
    rotatingPlate.maximumPlateSpeedMetersPerSecond = 4.0e-16 * unitGrid->planetRadiusMeters;
    auto tracerCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    std::uint32_t sourceCell = 0U;
    double bestEastDot = -2.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        if (unitGrid->cellDirections[cellIndex].coordinateX > bestEastDot) {
            bestEastDot = unitGrid->cellDirections[cellIndex].coordinateX;
            sourceCell = static_cast<std::uint32_t>(cellIndex);
        }
    }
    const double tracerMassPerSquareMeter = 12'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
    tracerCrust.cells[sourceCell].continentalFelsicMassPerSquareMeter = tracerMassPerSquareMeter;
    tracerCrust.cells[sourceCell].lithosphereAgeSeconds = 50.0e6 * secondsPerYear;
    tracerCrust.cells[sourceCell].plateThermalAgeSeconds = 50.0e6 * secondsPerYear;
    refreshDerivedCrustCellProperties(tracerCrust.cells[sourceCell]);
    const double initialTracerKilograms = tracerMassPerSquareMeter * unitGrid->cellAreasSquareMeters[sourceCell];
    tracerCrust.massLedger.currentMantleMassKilograms -= initialTracerKilograms;
    tracerCrust.massLedger.totalContinentalFelsicMassKilograms = initialTracerKilograms;
    const auto coldThermal = makeColdThermal();
    const bool tracerAdvected =
        advanceCrustEvolutionPlanetState(*unitGrid, coldThermal, rotatingPlate, 1'500.0, 9.80665, true,
                                         2.0e6 * secondsPerYear, 52.0e6 * secondsPerYear, tracerCrust);
    double negativeZMass = 0.0;
    double positiveZMass = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        if (cellIndex == sourceCell) {
            continue;
        }
        const double mass = tracerCrust.cells[cellIndex].continentalFelsicMassPerSquareMeter *
                            unitGrid->cellAreasSquareMeters[cellIndex];
        if (unitGrid->cellDirections[cellIndex].coordinateZ < 0.0) {
            negativeZMass += mass;
        } else {
            positiveZMass += mass;
        }
    }
    requireSimulationCondition(
        failureCount,
        tracerAdvected && negativeZMass > 0.05 * initialTracerKilograms && negativeZMass > 20.0 * positiveZMass &&
            std::abs(tracerCrust.massLedger.relativeMassBalanceResidual) < 1.0e-13,
        "Non-uniform Stokes tracer rotates strictly in the omega x r direction (+X -> -Z) while conserving mass");

    // 2. Buoyancy-gated subduction: two positively buoyant 1 Myr oceanic columns converging produce ZERO subduction,
    // ZERO arc magmatism, and ZERO slab pull; a mature 100 Myr slab with a fresh hotspot cap keeps active slab pull.
    const auto youngPlates = makeTwoHemispherePlates(2.0e-16, tectonicPlates::PlateBoundaryKind::Convergent);
    auto youngCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    double youngExtracted = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        youngCrust.cells[cellIndex].oceanicBasaltMassPerSquareMeter =
            10'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
        youngCrust.cells[cellIndex].lithosphereAgeSeconds = 1.0e6 * secondsPerYear;
        youngCrust.cells[cellIndex].plateThermalAgeSeconds = 1.0e6 * secondsPerYear;
        refreshDerivedCrustCellProperties(youngCrust.cells[cellIndex]);
        youngExtracted +=
            youngCrust.cells[cellIndex].oceanicBasaltMassPerSquareMeter * unitGrid->cellAreasSquareMeters[cellIndex];
    }
    youngCrust.massLedger.currentMantleMassKilograms -= youngExtracted;
    youngCrust.massLedger.totalOceanicBasaltMassKilograms = youngExtracted;
    const bool youngConverged =
        advanceCrustEvolutionPlanetState(*unitGrid, coldThermal, youngPlates, 1'500.0, 9.80665, true,
                                         1.0e6 * secondsPerYear, 2.0e6 * secondsPerYear, youngCrust);
    requireSimulationCondition(
        failureCount,
        youngConverged && youngCrust.totalSubductionLengthMeters == 0.0 &&
            youngCrust.meanSlabPullForcePerMeterNewtons == 0.0 &&
            youngCrust.massLedger.totalContinentalFelsicMassKilograms == 0.0 &&
            youngCrust.massLedger.cumulativeMantleToContinentalMassKilograms == 0.0,
        "Two converging positively buoyant young oceanic plates cannot initiate subduction or form arc crust");

    auto hotspotThermal = makeColdThermal(1'650.0);
    hotspotThermal[0U].mantlePotentialTemperatureKelvin = 1'780.0;
    hotspotThermal[0U].mantleUpwellingVelocityMetersPerSecond = 0.08 / secondsPerYear;
    auto cappedSlabCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    double cappedExtracted = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        cappedSlabCrust.cells[cellIndex].oceanicBasaltMassPerSquareMeter =
            8'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
        cappedSlabCrust.cells[cellIndex].lithosphereAgeSeconds = 100.0e6 * secondsPerYear;
        cappedSlabCrust.cells[cellIndex].plateThermalAgeSeconds = 100.0e6 * secondsPerYear;
        refreshDerivedCrustCellProperties(cappedSlabCrust.cells[cellIndex]);
        cappedExtracted += cappedSlabCrust.cells[cellIndex].oceanicBasaltMassPerSquareMeter *
                           unitGrid->cellAreasSquareMeters[cellIndex];
    }
    cappedSlabCrust.massLedger.currentMantleMassKilograms -= cappedExtracted;
    cappedSlabCrust.massLedger.totalOceanicBasaltMassKilograms = cappedExtracted;
    auto stationaryPlate = rotatingPlate;
    stationaryPlate.plates[0U].eulerPoleAngularVelocityRadiansPerSecond = {};
    stationaryPlate.maximumPlateSpeedMetersPerSecond = 0.0;
    const bool cappedAdvanced =
        advanceCrustEvolutionPlanetState(*unitGrid, hotspotThermal, stationaryPlate, 1'650.0, 9.80665, true,
                                         10.0e6 * secondsPerYear, 110.0e6 * secondsPerYear, cappedSlabCrust);
    const double cappedSlabBuoyancy =
        computeColumnSubductionBuoyancyKilogramsPerSquareMeter(cappedSlabCrust.cells[0U], 1'600.0, 288.0);
    requireSimulationCondition(
        failureCount,
        cappedAdvanced && cappedSlabCrust.cells[0U].hotspotVolcanicFluxKilogramsPerSquareMeterSecond > 0.0 &&
            cappedSlabCrust.cells[0U].lithosphereAgeSeconds < cappedSlabCrust.cells[0U].plateThermalAgeSeconds &&
            cappedSlabCrust.cells[0U].plateThermalAgeSeconds >= 109.9e6 * secondsPerYear &&
            computeSlabPullForcePerMeterNewtons(cappedSlabBuoyancy, 9.80665) > 2.0e12,
        "Fresh intraplate hotspot volcanic cap lowers rock age without rejuvenating thermal plate age or slab pull");

    // 3. Zero-gravity thick-crust ablation: 65 km continental + 25 km mafic column has zero spreading, zero
    // delamination, and zero slab pull at g = 0.
    auto zeroGravityThickCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    const double thickContinentalMass = 65'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
    const double thickBasaltMass = 25'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    zeroGravityThickCrust.cells[0U].continentalFelsicMassPerSquareMeter = thickContinentalMass;
    zeroGravityThickCrust.cells[0U].oceanicBasaltMassPerSquareMeter = thickBasaltMass;
    zeroGravityThickCrust.cells[0U].lithosphereAgeSeconds = 500.0e6 * secondsPerYear;
    zeroGravityThickCrust.cells[0U].plateThermalAgeSeconds = 500.0e6 * secondsPerYear;
    refreshDerivedCrustCellProperties(zeroGravityThickCrust.cells[0U]);
    const double initialThickTotal = (thickContinentalMass + thickBasaltMass) * unitGrid->cellAreasSquareMeters[0U];
    zeroGravityThickCrust.massLedger.currentMantleMassKilograms -= initialThickTotal;
    zeroGravityThickCrust.massLedger.totalContinentalFelsicMassKilograms =
        thickContinentalMass * unitGrid->cellAreasSquareMeters[0U];
    zeroGravityThickCrust.massLedger.totalOceanicBasaltMassKilograms =
        thickBasaltMass * unitGrid->cellAreasSquareMeters[0U];
    const bool zeroGravityThickSucceeded =
        advanceCrustEvolutionPlanetState(*unitGrid, coldThermal, stationaryPlate, 1'500.0, 0.0, true,
                                         50.0e6 * secondsPerYear, 550.0e6 * secondsPerYear, zeroGravityThickCrust);
    requireSimulationCondition(
        failureCount,
        zeroGravityThickSucceeded &&
            zeroGravityThickCrust.cells[0U].continentalFelsicMassPerSquareMeter == thickContinentalMass &&
            zeroGravityThickCrust.cells[0U].oceanicBasaltMassPerSquareMeter == thickBasaltMass &&
            zeroGravityThickCrust.massLedger.cumulativeBasaltToMantleRecycledMassKilograms == 0.0 &&
            zeroGravityThickCrust.massLedger.cumulativeContinentalToMantleRecycledMassKilograms == 0.0 &&
            zeroGravityThickCrust.meanSlabPullForcePerMeterNewtons == 0.0,
        "Zero-gravity thick crust experiences zero gravitational spreading, zero delamination, and zero slab pull");

    // 4. Multi-subcycle subduction with sediment verifies exact cell-vs-edge arc flux conservation and cumulative
    // sediment recycling ledger closure.
    const auto fastConvergentPlates = makeTwoHemispherePlates(4.0e-15, tectonicPlates::PlateBoundaryKind::Convergent);
    auto sedimentSubductionCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    double initialSubductionMass = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        const bool northern = unitGrid->cellDirections[cellIndex].coordinateY >= 0.0;
        auto& cell = sedimentSubductionCrust.cells[cellIndex];
        cell.oceanicBasaltMassPerSquareMeter = 8'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
        cell.sedimentMassPerSquareMeter = 1'000.0 * sedimentDensityKilogramsPerCubicMeter;
        cell.lithosphereAgeSeconds = (northern ? 120.0e6 : 40.0e6) * secondsPerYear;
        cell.plateThermalAgeSeconds = (northern ? 120.0e6 : 40.0e6) * secondsPerYear;
        refreshDerivedCrustCellProperties(cell);
        initialSubductionMass += (cell.oceanicBasaltMassPerSquareMeter + cell.sedimentMassPerSquareMeter) *
                                 unitGrid->cellAreasSquareMeters[cellIndex];
    }
    sedimentSubductionCrust.massLedger.currentMantleMassKilograms -= initialSubductionMass;
    summarizeCrustPlanetState(*unitGrid, 120.0e6 * secondsPerYear, sedimentSubductionCrust);
    const bool multiSubcycleSucceeded =
        advanceCrustEvolutionPlanetState(*unitGrid, coldThermal, fastConvergentPlates, 1'500.0, 9.80665, true,
                                         12.0e6 * secondsPerYear, 132.0e6 * secondsPerYear, sedimentSubductionCrust);
    double summedCellArcFlux = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        summedCellArcFlux += sedimentSubductionCrust.cells[cellIndex].arcMagmatismFluxKilogramsPerSquareMeterSecond *
                             unitGrid->cellAreasSquareMeters[cellIndex];
    }
    double summedEdgeArcFlux = 0.0;
    bool sawAttributedSubductionFlux = false;
    for (const auto& edgeState : sedimentSubductionCrust.edges) {
        summedEdgeArcFlux += edgeState.arcFelsicProductionKilogramsPerSecond;
        if (edgeState.subductedBasaltFluxKilogramsPerSecond > 0.0 && edgeState.fluxSubductingSide != 0) {
            sawAttributedSubductionFlux = true;
        }
    }
    const auto& sedimentLedger = sedimentSubductionCrust.massLedger;
    const double reconstructedMantle = sedimentLedger.initialTotalSilicateMassKilograms - initialSubductionMass +
                                       sedimentLedger.cumulativeBasaltToMantleRecycledMassKilograms +
                                       sedimentLedger.cumulativeContinentalToMantleRecycledMassKilograms +
                                       sedimentLedger.cumulativeSedimentToMantleRecycledMassKilograms -
                                       sedimentLedger.cumulativeMantleToBasaltMassKilograms -
                                       sedimentLedger.cumulativeMantleToContinentalMassKilograms;
    requireSimulationCondition(
        failureCount,
        multiSubcycleSucceeded && summedEdgeArcFlux > 0.0 && sawAttributedSubductionFlux &&
            sedimentLedger.cumulativeSedimentToMantleRecycledMassKilograms > 0.0 &&
            std::abs(summedCellArcFlux - summedEdgeArcFlux) <= 1.0e-12 * summedEdgeArcFlux &&
            std::abs(sedimentLedger.currentMantleMassKilograms - reconstructedMantle) <=
                1.0e-13 * sedimentLedger.initialTotalSilicateMassKilograms,
        "Multi-subcycle subduction conserves cell-vs-edge arc flux (<1e-12) and logs cumulative sediment recycling");

    // 5. Courant subcycle overflow, non-finite speed/columns, and zero-area grids reject atomically without UB.
    auto courantedPlates = fastConvergentPlates;
    courantedPlates.maximumPlateSpeedMetersPerSecond = 1.0e6;
    const auto snapshotBeforeReject = sedimentSubductionCrust;
    const bool courantRejected = !advanceCrustEvolutionPlanetState(
        *unitGrid, coldThermal, courantedPlates, 1'500.0, 9.80665, true, 1.0e15, 1.0e15, sedimentSubductionCrust);
    courantedPlates.maximumPlateSpeedMetersPerSecond = std::numeric_limits<double>::infinity();
    const bool infiniteSpeedRejected = !advanceCrustEvolutionPlanetState(
        *unitGrid, coldThermal, courantedPlates, 1'500.0, 9.80665, true, 1.0e6, 1.0e6, sedimentSubductionCrust);
    auto nonFiniteColumnCrust = snapshotBeforeReject;
    nonFiniteColumnCrust.cells[0U].lithosphereAgeSeconds = std::numeric_limits<double>::quiet_NaN();
    const bool nonFiniteAgeRejected = !advanceCrustEvolutionPlanetState(
        *unitGrid, coldThermal, stationaryPlate, 1'500.0, 9.80665, true, 0.0, 0.0, nonFiniteColumnCrust);
    sphere::VoronoiSphereGrid emptyGrid{};
    CrustPlanetState emptyState{};
    summarizeCrustPlanetState(emptyGrid, 0.0, emptyState);
    requireSimulationCondition(
        failureCount,
        courantRejected && infiniteSpeedRejected && nonFiniteAgeRejected &&
            areCrustPlanetStatesBitIdentical(sedimentSubductionCrust, snapshotBeforeReject) &&
            emptyState.continentalAreaFraction == 0.0,
        "Courant overflow, non-finite inputs, and empty grids reject atomically without UB or stale state");

    // 6. Direct SolvePlateEulerMotion tests: exact midpoint-normal slab-pull torque symmetry, stale plate-pair
    // rejection, mismatched forcing-span rejection, and collisional margin braking.
    auto forcingPlates = makeTwoHemispherePlates(0.0, tectonicPlates::PlateBoundaryKind::Convergent);
    std::vector<tectonicPlates::PlateEdgeCrustForcing> forcings(unitGrid->edges.size());
    std::size_t testBoundaryEdge = 0U;
    for (std::size_t edgeIndex = 0U; edgeIndex < unitGrid->edges.size(); ++edgeIndex) {
        const auto& edge = unitGrid->edges[edgeIndex];
        if (forcingPlates.cells[edge.firstCellIndex].plateIdentifier !=
            forcingPlates.cells[edge.secondCellIndex].plateIdentifier) {
            testBoundaryEdge = edgeIndex;
            break;
        }
    }
    const auto& boundaryEdge = unitGrid->edges[testBoundaryEdge];
    const std::uint32_t firstPlateIdentifier = forcingPlates.cells[boundaryEdge.firstCellIndex].plateIdentifier;
    const std::uint32_t secondPlateIdentifier = forcingPlates.cells[boundaryEdge.secondCellIndex].plateIdentifier;

    forcings[testBoundaryEdge] = {
        .expectedFirstPlateIdentifier = firstPlateIdentifier,
        .expectedSecondPlateIdentifier = secondPlateIdentifier,
        .subductingSide = -1,
        .slabPullForcePerMeterNewtons = 5.0e12,
    };
    auto firstPullPlates = forcingPlates;
    const bool firstPullSolved =
        tectonicPlates::solvePlateEulerMotionAndBoundaries(*unitGrid, coldThermal, 9.80665, firstPullPlates, forcings);

    forcings[testBoundaryEdge].subductingSide = 1;
    auto secondPullPlates = forcingPlates;
    const bool secondPullSolved =
        tectonicPlates::solvePlateEulerMotionAndBoundaries(*unitGrid, coldThermal, 9.80665, secondPullPlates, forcings);

    forcings[testBoundaryEdge].expectedFirstPlateIdentifier = 999U;
    auto staleForcingPlates = forcingPlates;
    const bool staleForcingSolved = tectonicPlates::solvePlateEulerMotionAndBoundaries(*unitGrid, coldThermal, 9.80665,
                                                                                       staleForcingPlates, forcings);

    std::vector<tectonicPlates::PlateEdgeCrustForcing> shortForcings(1U);
    auto mismatchedForcingPlates = forcingPlates;
    const bool mismatchedForcingRejected = !tectonicPlates::solvePlateEulerMotionAndBoundaries(
        *unitGrid, coldThermal, 9.80665, mismatchedForcingPlates, shortForcings);

    requireSimulationCondition(
        failureCount,
        firstPullSolved && secondPullSolved && staleForcingSolved && mismatchedForcingRejected &&
            firstPullPlates.rootMeanSquarePlateSpeedMetersPerSecond > 0.0 &&
            std::abs(firstPullPlates.rootMeanSquarePlateSpeedMetersPerSecond -
                     secondPullPlates.rootMeanSquarePlateSpeedMetersPerSecond) <=
                1.0e-12 * firstPullPlates.rootMeanSquarePlateSpeedMetersPerSecond &&
            staleForcingPlates.rootMeanSquarePlateSpeedMetersPerSecond == 0.0,
        "SolvePlateEulerMotion slab-pull midpoint torque is antisymmetric, ignores stale plate pairs, and rejects "
        "mismatched forcing spans");

    // 7. Orogenic thickening rate invariants: zero on uniform rigid rotating continental plate, positive & matching
    // dH_felsic/dt on head-on continental collision sutures, and globally area-conservative (zero integral).
    auto uniformContinentalCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    const double initialContinentalThicknessMeters = 30'000.0;
    const double initialContinentalColumnMass =
        initialContinentalThicknessMeters * continentalFelsicDensityKilogramsPerCubicMeter;
    double initialContinentalTotalMass = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        auto& cell = uniformContinentalCrust.cells[cellIndex];
        cell.continentalFelsicMassPerSquareMeter = initialContinentalColumnMass;
        cell.lithosphereAgeSeconds = 500.0e6 * secondsPerYear;
        cell.plateThermalAgeSeconds = 500.0e6 * secondsPerYear;
        refreshDerivedCrustCellProperties(cell);
        initialContinentalTotalMass += initialContinentalColumnMass * unitGrid->cellAreasSquareMeters[cellIndex];
    }
    uniformContinentalCrust.massLedger.currentMantleMassKilograms -= initialContinentalTotalMass;
    summarizeCrustPlanetState(*unitGrid, 500.0e6 * secondsPerYear, uniformContinentalCrust);

    auto rigidRotatingContinental = uniformContinentalCrust;
    const bool rigidRotated =
        advanceCrustEvolutionPlanetState(*unitGrid, coldThermal, rotatingPlate, 1'500.0, 9.80665, true,
                                         1.0e6 * secondsPerYear, 501.0e6 * secondsPerYear, rigidRotatingContinental);
    double maximumRigidOrogenicRate = 0.0;
    for (const auto& cell : rigidRotatingContinental.cells) {
        maximumRigidOrogenicRate =
            std::max(maximumRigidOrogenicRate, std::abs(cell.orogenicThickeningRateMetersPerSecond));
    }

    auto collidingContinental = uniformContinentalCrust;
    const double collisionStepSeconds = 1.0e6 * secondsPerYear;
    const auto collidingPlates = makeTwoHemispherePlates(2.0e-16, tectonicPlates::PlateBoundaryKind::Convergent);
    const bool collisionStepped =
        advanceCrustEvolutionPlanetState(*unitGrid, coldThermal, collidingPlates, 1'500.0, 9.80665, true,
                                         collisionStepSeconds, 501.0e6 * secondsPerYear, collidingContinental);
    std::vector<std::uint8_t> isCollisionSutureCell(unitGrid->totalCellCount, 0U);
    for (std::size_t edgeIndex = 0U; edgeIndex < unitGrid->edges.size(); ++edgeIndex) {
        if (collidingContinental.edges[edgeIndex].boundaryRole == CrustBoundaryRole::ContinentalCollision) {
            isCollisionSutureCell[unitGrid->edges[edgeIndex].firstCellIndex] = 1U;
            isCollisionSutureCell[unitGrid->edges[edgeIndex].secondCellIndex] = 1U;
        }
    }
    bool sawPositiveSutureThickening = false;
    bool allCellsMatchedFelsicRate = true;
    double signedOrogenicAreaIntegral = 0.0;
    double absoluteOrogenicAreaIntegral = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        const auto& cell = collidingContinental.cells[cellIndex];
        const double area = unitGrid->cellAreasSquareMeters[cellIndex];
        const double actualFelsicRate =
            (computeContinentalThicknessMeters(cell) - initialContinentalThicknessMeters) / collisionStepSeconds;
        const double rateTolerance = 1.0e-12 * std::max(1.0e-12, std::abs(actualFelsicRate));
        if (std::abs(cell.orogenicThickeningRateMetersPerSecond - actualFelsicRate) > rateTolerance) {
            allCellsMatchedFelsicRate = false;
        }
        if (isCollisionSutureCell[cellIndex] != 0U && cell.orogenicThickeningRateMetersPerSecond > 0.0) {
            sawPositiveSutureThickening = true;
        }
        signedOrogenicAreaIntegral += cell.orogenicThickeningRateMetersPerSecond * area;
        absoluteOrogenicAreaIntegral += std::abs(cell.orogenicThickeningRateMetersPerSecond) * area;
    }
    requireSimulationCondition(
        failureCount,
        rigidRotated && maximumRigidOrogenicRate < 1.0e-20 && collisionStepped && sawPositiveSutureThickening &&
            allCellsMatchedFelsicRate && absoluteOrogenicAreaIntegral > 0.0 &&
            std::abs(signedOrogenicAreaIntegral) <= 1.0e-12 * absoluteOrogenicAreaIntegral,
        "Orogenic thickening rate vanishes on uniform rigid plates, matches dH_felsic/dt on head-on collision sutures, "
        "and integrates globally to zero");

    // 8. Coupled mantle-crust subduction slab cooling & arc HPE enrichment: cold 500 K oceanic basalt subducting into
    // 1,550 K upper mantle chills overriding trench upper mantle, enriches arc crust in HPE, and conserves total
    // silicate mass, total upperMantle+crust enthalpy, and total upperMantle+crust HPE to <1e-13.
    const double unitTotalColumnMass =
        secularThermal::mantleTotalMassKilograms / unitGrid->totalSurfaceAreaSquareMeters;
    const double unitBaseUpperMass = secularThermal::upperMantleMassFraction * unitTotalColumnMass;
    const double unitLowerMass = secularThermal::lowerMantleMassFraction * unitTotalColumnMass;
    auto coupledCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    std::vector<double> coupledUpperMasses(unitGrid->totalCellCount, 0.0);
    std::vector<double> coupledUpperEnthalpies(unitGrid->totalCellCount, 0.0);
    std::vector<double> coupledUpperRadiogenic(unitGrid->totalCellCount, 0.0);
    const std::vector<double> coupledLowerRadiogenic(unitGrid->totalCellCount, unitLowerMass);
    double initialCoupledTotalMass = 0.0;
    double initialCoupledTotalEnthalpy = 0.0;
    double initialCoupledTotalRadiogenic = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        const bool northern = unitGrid->cellDirections[cellIndex].coordinateY >= 0.0;
        const double area = unitGrid->cellAreasSquareMeters[cellIndex];
        auto& cell = coupledCrust.cells[cellIndex];
        const double basaltMass = 8'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
        cell.oceanicBasaltMassPerSquareMeter = basaltMass;
        cell.crustColumnEnthalpyJoulesPerSquareMeter =
            secularThermal::computeMantleColumnEnthalpyJoulesPerSquareMeter(500.0, basaltMass);
        cell.crustMeanTemperatureKelvin = 500.0;
        cell.oceanicBasaltRadiogenicMassPerSquareMeter = basaltMass;
        cell.crustRadiogenicMassPerSquareMeter = basaltMass;
        cell.lithosphereAgeSeconds = (northern ? 120.0e6 : 40.0e6) * secondsPerYear;
        cell.plateThermalAgeSeconds = (northern ? 120.0e6 : 40.0e6) * secondsPerYear;
        refreshDerivedCrustCellProperties(cell);
        coupledUpperMasses[cellIndex] = unitBaseUpperMass - basaltMass;
        coupledUpperEnthalpies[cellIndex] =
            secularThermal::computeMantleColumnEnthalpyJoulesPerSquareMeter(1550.0, coupledUpperMasses[cellIndex]);
        coupledUpperRadiogenic[cellIndex] = unitBaseUpperMass - basaltMass;
        initialCoupledTotalMass += (coupledUpperMasses[cellIndex] + unitLowerMass + basaltMass) * area;
        initialCoupledTotalEnthalpy +=
            (coupledUpperEnthalpies[cellIndex] + cell.crustColumnEnthalpyJoulesPerSquareMeter) * area;
        initialCoupledTotalRadiogenic += (coupledUpperRadiogenic[cellIndex] + coupledLowerRadiogenic[cellIndex] +
                                          cell.crustRadiogenicMassPerSquareMeter) *
                                         area;
    }
    coupledCrust.massLedger.currentMantleMassKilograms =
        secularThermal::mantleTotalMassKilograms -
        8'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter * unitGrid->totalSurfaceAreaSquareMeters;
    summarizeCrustPlanetState(*unitGrid, 120.0e6 * secondsPerYear, coupledCrust);
    MantleCrustThermalCoupling unitCoupling{
        .lowerMantleColumnMassKilogramsPerSquareMeter = unitLowerMass,
        .instantaneousRadiogenicPowerWattsPerKilogram = 5.2e-12,
        .upperMantleColumnMassesKilogramsPerSquareMeter = coupledUpperMasses,
        .upperMantleEnthalpiesJoulesPerSquareMeter = coupledUpperEnthalpies,
        .upperMantleRadiogenicMassesPerSquareMeter = coupledUpperRadiogenic,
        .lowerMantleRadiogenicMassesPerSquareMeter = coupledLowerRadiogenic,
    };
    const bool coupledSubductionSucceeded =
        advanceCrustEvolutionPlanetState(*unitGrid, coldThermal, fastConvergentPlates, 1550.0, 9.80665, true,
                                         5.0e6 * secondsPerYear, 125.0e6 * secondsPerYear, coupledCrust, &unitCoupling);
    double finalCoupledTotalMass = 0.0;
    double finalCoupledTotalEnthalpy = 0.0;
    double finalCoupledTotalRadiogenic = 0.0;
    bool sawSlabCoolingAndMantleChill = false;
    bool sawArcRadiogenicEnrichment = false;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        const double area = unitGrid->cellAreasSquareMeters[cellIndex];
        const auto& cell = coupledCrust.cells[cellIndex];
        const double crustMass = cell.oceanicBasaltMassPerSquareMeter + cell.continentalFelsicMassPerSquareMeter +
                                 cell.sedimentMassPerSquareMeter;
        finalCoupledTotalMass += (coupledUpperMasses[cellIndex] + unitLowerMass + crustMass) * area;
        finalCoupledTotalEnthalpy +=
            (coupledUpperEnthalpies[cellIndex] + cell.crustColumnEnthalpyJoulesPerSquareMeter) * area;
        finalCoupledTotalRadiogenic += (coupledUpperRadiogenic[cellIndex] + coupledLowerRadiogenic[cellIndex] +
                                        cell.crustRadiogenicMassPerSquareMeter) *
                                       area;
        const double postUpperTemperature = secularThermal::invertMantleTemperatureFromEnthalpyKelvin(
            coupledUpperEnthalpies[cellIndex], coupledUpperMasses[cellIndex], 1550.0);
        if (cell.slabCoolingHeatFluxWattsPerSquareMeter < -1.0e-4 && postUpperTemperature < 1550.0) {
            sawSlabCoolingAndMantleChill = true;
        }
        if (cell.continentalFelsicMassPerSquareMeter > 0.0 &&
            cell.continentalFelsicRadiogenicMassPerSquareMeter > 2.0 * cell.continentalFelsicMassPerSquareMeter) {
            sawArcRadiogenicEnrichment = true;
        }
    }
    requireSimulationCondition(
        failureCount,
        coupledSubductionSucceeded && sawSlabCoolingAndMantleChill && sawArcRadiogenicEnrichment &&
            std::abs(finalCoupledTotalMass - initialCoupledTotalMass) <= 1.0e-13 * initialCoupledTotalMass &&
            std::abs(finalCoupledTotalEnthalpy - initialCoupledTotalEnthalpy) <=
                1.0e-13 * initialCoupledTotalEnthalpy &&
            std::abs(finalCoupledTotalRadiogenic - initialCoupledTotalRadiogenic) <=
                1.0e-13 * initialCoupledTotalRadiogenic,
        "Coupled subduction chills trench upper mantle (slab cooling), enriches arc HPE, and conserves mass, enthalpy, "
        "and HPE to <1e-13");

    // 9. Per-lithology HPE fidelity: (a) selective mafic basalt gravitational spreading on a mixed basalt+felsic cell
    // leaves felsic HPE completely untouched; (b) subduction of an HPE-rich slab into a completely HPE-depleted mantle
    // wedge (upperMantleRadiogenic == 0) still enriches the overriding arc strictly from the subducted slab.
    auto selectiveSpreadCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    std::vector<double> spreadUpperMasses(unitGrid->totalCellCount, unitBaseUpperMass);
    std::vector<double> spreadUpperEnthalpies(unitGrid->totalCellCount, 0.0);
    std::vector<double> spreadUpperRadiogenic(unitGrid->totalCellCount, unitBaseUpperMass);
    const double mixedBasaltColumnMass = 30'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    const double mixedFelsicColumnMass = 25'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
    const double targetFelsicRadiogenic = 20.0 * mixedFelsicColumnMass;
    double initialSpreadCrustMass = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        const double area = unitGrid->cellAreasSquareMeters[cellIndex];
        auto& cell = selectiveSpreadCrust.cells[cellIndex];
        const bool highBasaltCell = (cellIndex == 0U);
        cell.oceanicBasaltMassPerSquareMeter = highBasaltCell ? mixedBasaltColumnMass : 0.0;
        cell.continentalFelsicMassPerSquareMeter = mixedFelsicColumnMass;
        cell.oceanicBasaltRadiogenicMassPerSquareMeter = 0.0;
        cell.continentalFelsicRadiogenicMassPerSquareMeter = highBasaltCell ? targetFelsicRadiogenic : 0.0;
        cell.crustRadiogenicMassPerSquareMeter = cell.continentalFelsicRadiogenicMassPerSquareMeter;
        const double totalColumn = cell.oceanicBasaltMassPerSquareMeter + cell.continentalFelsicMassPerSquareMeter;
        cell.crustColumnEnthalpyJoulesPerSquareMeter =
            secularThermal::computeMantleColumnEnthalpyJoulesPerSquareMeter(650.0, totalColumn);
        cell.crustMeanTemperatureKelvin = 650.0;
        refreshDerivedCrustCellProperties(cell);
        spreadUpperMasses[cellIndex] = unitBaseUpperMass - totalColumn;
        spreadUpperEnthalpies[cellIndex] =
            secularThermal::computeMantleColumnEnthalpyJoulesPerSquareMeter(1550.0, spreadUpperMasses[cellIndex]);
        spreadUpperRadiogenic[cellIndex] = unitBaseUpperMass - cell.crustRadiogenicMassPerSquareMeter;
        initialSpreadCrustMass += totalColumn * area;
    }
    selectiveSpreadCrust.massLedger.currentMantleMassKilograms =
        secularThermal::mantleTotalMassKilograms - initialSpreadCrustMass;
    summarizeCrustPlanetState(*unitGrid, 100.0e6 * secondsPerYear, selectiveSpreadCrust);
    MantleCrustThermalCoupling spreadCoupling{
        .lowerMantleColumnMassKilogramsPerSquareMeter = unitLowerMass,
        .instantaneousRadiogenicPowerWattsPerKilogram = 5.2e-12,
        .upperMantleColumnMassesKilogramsPerSquareMeter = spreadUpperMasses,
        .upperMantleEnthalpiesJoulesPerSquareMeter = spreadUpperEnthalpies,
        .upperMantleRadiogenicMassesPerSquareMeter = spreadUpperRadiogenic,
        .lowerMantleRadiogenicMassesPerSquareMeter = coupledLowerRadiogenic,
    };
    const auto staticPlates = tectonicPlates::initializeTectonicPlatePlanetState(*unitGrid);
    const bool selectiveSpreadSucceeded = advanceCrustEvolutionPlanetState(
        *unitGrid, coldThermal, staticPlates, 1550.0, 9.80665, true, 1.0e6 * secondsPerYear, 101.0e6 * secondsPerYear,
        selectiveSpreadCrust, &spreadCoupling);
    const bool basaltSpreadMovedMass =
        selectiveSpreadCrust.cells[0U].oceanicBasaltMassPerSquareMeter < mixedBasaltColumnMass - 1.0;
    const bool felsicRadiogenicUntouched =
        std::abs(selectiveSpreadCrust.cells[0U].continentalFelsicRadiogenicMassPerSquareMeter -
                 targetFelsicRadiogenic) <= 1.0e-12 * targetFelsicRadiogenic;

    // Depleted-wedge subduction: overriding southern wedge starts with 0.0 HPE, subducting northern basalt carries HPE.
    auto depletedWedgeCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    std::vector<double> depletedUpperMasses(unitGrid->totalCellCount, 0.0);
    std::vector<double> depletedUpperEnthalpies(unitGrid->totalCellCount, 0.0);
    std::vector<double> depletedUpperRadiogenic(unitGrid->totalCellCount, 0.0);
    std::vector<double> depletedLowerRadiogenic(unitGrid->totalCellCount, unitLowerMass);
    double totalSlabRadiogenicBudget = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        const bool northern = unitGrid->cellDirections[cellIndex].coordinateY >= 0.0;
        const double area = unitGrid->cellAreasSquareMeters[cellIndex];
        auto& cell = depletedWedgeCrust.cells[cellIndex];
        const double basaltMass = 8'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
        cell.oceanicBasaltMassPerSquareMeter = basaltMass;
        cell.crustColumnEnthalpyJoulesPerSquareMeter =
            secularThermal::computeMantleColumnEnthalpyJoulesPerSquareMeter(500.0, basaltMass);
        cell.crustMeanTemperatureKelvin = 500.0;
        cell.oceanicBasaltRadiogenicMassPerSquareMeter = northern ? (5.0 * basaltMass) : 0.0;
        cell.crustRadiogenicMassPerSquareMeter = cell.oceanicBasaltRadiogenicMassPerSquareMeter;
        cell.lithosphereAgeSeconds = (northern ? 120.0e6 : 40.0e6) * secondsPerYear;
        cell.plateThermalAgeSeconds = (northern ? 120.0e6 : 40.0e6) * secondsPerYear;
        refreshDerivedCrustCellProperties(cell);
        depletedUpperMasses[cellIndex] = unitBaseUpperMass - basaltMass;
        depletedUpperEnthalpies[cellIndex] =
            secularThermal::computeMantleColumnEnthalpyJoulesPerSquareMeter(1550.0, depletedUpperMasses[cellIndex]);
        depletedUpperRadiogenic[cellIndex] = 0.0;
        totalSlabRadiogenicBudget += cell.crustRadiogenicMassPerSquareMeter * area;
    }
    // Balance lower-mantle radiogenic mass so global BSE inventory starts exact at mantleTotalMassKilograms.
    const double lowerAdjustment =
        (secularThermal::mantleTotalMassKilograms - totalSlabRadiogenicBudget) / unitGrid->totalSurfaceAreaSquareMeters;
    std::fill(depletedLowerRadiogenic.begin(), depletedLowerRadiogenic.end(), lowerAdjustment);
    depletedWedgeCrust.massLedger.currentMantleMassKilograms =
        secularThermal::mantleTotalMassKilograms -
        8'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter * unitGrid->totalSurfaceAreaSquareMeters;
    summarizeCrustPlanetState(*unitGrid, 120.0e6 * secondsPerYear, depletedWedgeCrust);
    MantleCrustThermalCoupling depletedCoupling{
        .lowerMantleColumnMassKilogramsPerSquareMeter = unitLowerMass,
        .instantaneousRadiogenicPowerWattsPerKilogram = 5.2e-12,
        .upperMantleColumnMassesKilogramsPerSquareMeter = depletedUpperMasses,
        .upperMantleEnthalpiesJoulesPerSquareMeter = depletedUpperEnthalpies,
        .upperMantleRadiogenicMassesPerSquareMeter = depletedUpperRadiogenic,
        .lowerMantleRadiogenicMassesPerSquareMeter = depletedLowerRadiogenic,
    };
    const bool depletedSubductionSucceeded = advanceCrustEvolutionPlanetState(
        *unitGrid, coldThermal, fastConvergentPlates, 1550.0, 9.80665, true, 5.0e6 * secondsPerYear,
        125.0e6 * secondsPerYear, depletedWedgeCrust, &depletedCoupling);
    bool depletedArcReceivedSlabRadiogenic = false;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        if (unitGrid->cellDirections[cellIndex].coordinateY < 0.0 &&
            depletedWedgeCrust.cells[cellIndex].continentalFelsicMassPerSquareMeter > 0.0 &&
            depletedWedgeCrust.cells[cellIndex].continentalFelsicRadiogenicMassPerSquareMeter > 0.0) {
            depletedArcReceivedSlabRadiogenic = true;
        }
    }
    requireSimulationCondition(
        failureCount,
        selectiveSpreadSucceeded && basaltSpreadMovedMass && felsicRadiogenicUntouched && depletedSubductionSucceeded &&
            depletedArcReceivedSlabRadiogenic,
        "Per-lithology HPE keeps felsic HPE isolated during mafic basalt spreading and feeds depleted-wedge arcs "
        "from subducting slab HPE");
}

} // namespace derivean::simulation::test
