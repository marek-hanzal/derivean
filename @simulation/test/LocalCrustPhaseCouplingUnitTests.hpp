// Cohesive local crust phase-coupling & snapshot-synchronization test owner (364 lines): validates remelting,
// post-transport mixture inversion, atomic uncoupled enthalpy/HPE rejection, remelt-to-zero re-quench, and
// bidirectional same-snapshot 5 km plate-mask synchronization.
#pragma once

#include "SimulationTestSupport.hpp"
#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "crust-evolution/fn/ApplyCrustLocalProcesses.hpp"
#include "crust-evolution/fn/ApplyCrustThermalRemelting.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "crust-evolution/fn/PrepareCrustSubcycleWorkspace.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/ExecuteSecularThermalSubstep.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "secular-thermal/schema/SecularThermalSubstepWorkspace.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::test {

inline void verifyLocalCrustRemeltingAndCouplingEdgeCases(int& failureCount) {
    using namespace crustEvolution;
    using namespace secularThermal;

    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, 6'371'000.0);
    const std::size_t cellCount = grid->totalCellCount;
    const double cellArea = grid->cellAreasSquareMeters[0U];
    const double baseUpperMass =
        upperMantleMassFraction * (mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters);
    const double meltFraction = computeMantleMeltFraction(1'950.0);
    const double coolingFlux =
        computeMantleGeothermalHeatFluxWattsPerSquareMeter(1'950.0, 300.0, meltFraction, 9.80665);
    const SecularThermalCellState coolingMagmaCell{
        .mantlePotentialTemperatureKelvin = 1'950.0,
        .surfaceTemperatureKelvin = 300.0,
        .mantleMeltFraction = meltFraction,
        .geothermalHeatFluxWattsPerSquareMeter = coolingFlux,
        .mantleToCrustHeatFluxWattsPerSquareMeter = coolingFlux,
    };
    std::vector<SecularThermalCellState> uniformCoolingMagma(cellCount, coolingMagmaCell);
    auto stagnantPlates = tectonicPlates::initializeTectonicPlatePlanetState(*grid);

    // 1. Continuous remelting above phi_crust = 0.40, exact semigroup invariance, and < 1e-13 conservation.
    const auto runRemeltCase = [&](double crustTemperatureKelvin, double deltaSeconds, int stepCount,
                                   double& massErrorOutput, double& enthalpyErrorOutput,
                                   double& radiogenicErrorOutput) {
        double availableMantle = mantleTotalMassKilograms;
        double basaltKilograms = 4'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter * cellArea;
        double continentalKilograms = 2'000.0 * continentalFelsicDensityKilogramsPerCubicMeter * cellArea;
        double sedimentKilograms = 1'000.0 * sedimentDensityKilogramsPerCubicMeter * cellArea;
        const double initialTotalCrust = basaltKilograms + continentalKilograms + sedimentKilograms;
        double ageMassKilogramSeconds = initialTotalCrust * 10.0e6 * secondsPerYear;
        double crustEnthalpy = initialTotalCrust * 3.0e6;
        double basaltRadiogenic = basaltKilograms * 2.0;
        double continentalRadiogenic = continentalKilograms * 12.0;
        double sedimentRadiogenic = sedimentKilograms * 10.0;
        double upperMass = baseUpperMass * cellArea;
        double upperEnthalpy = upperMass * 2.5e6;
        double upperRadiogenic = upperMass;
        const double initialTotalMass = initialTotalCrust + upperMass;
        const double initialTotalEnthalpy = crustEnthalpy + upperEnthalpy;
        const double initialTotalRadiogenic =
            basaltRadiogenic + continentalRadiogenic + sedimentRadiogenic + upperRadiogenic;

        double reportedRecycledTotal = 0.0;
        for (int step = 0; step < stepCount; ++step) {
            const auto summary = applyLocalCrustThermalRemelting(
                crustTemperatureKelvin, deltaSeconds, true, availableMantle, basaltKilograms, continentalKilograms,
                sedimentKilograms, ageMassKilogramSeconds, crustEnthalpy, basaltRadiogenic, continentalRadiogenic,
                sedimentRadiogenic, upperMass, upperEnthalpy, upperRadiogenic);
            reportedRecycledTotal += summary.recycledBasaltKilograms + summary.recycledContinentalKilograms +
                                     summary.recycledSedimentKilograms;
        }
        const double finalCrustMass = basaltKilograms + continentalKilograms + sedimentKilograms;
        massErrorOutput = std::abs((finalCrustMass + upperMass) - initialTotalMass) / initialTotalMass;
        enthalpyErrorOutput = std::abs((crustEnthalpy + upperEnthalpy) - initialTotalEnthalpy) / initialTotalEnthalpy;
        radiogenicErrorOutput =
            std::abs((basaltRadiogenic + continentalRadiogenic + sedimentRadiogenic + upperRadiogenic) -
                     initialTotalRadiogenic) /
            initialTotalRadiogenic;
        if (std::abs(reportedRecycledTotal - (initialTotalCrust - finalCrustMass)) >
            1.0e-12 * std::max(1.0, initialTotalCrust)) {
            return -1.0;
        }
        return 1.0 - (finalCrustMass / initialTotalCrust);
    };
    double massError = 0.0;
    double enthalpyError = 0.0;
    double radiogenicError = 0.0;
    const double subLockupFraction =
        runRemeltCase(2'079.5, 100'000.0 * secondsPerYear, 1, massError, enthalpyError, radiogenicError);
    const double justAboveLockupFraction =
        runRemeltCase(2'082.0, 100'000.0 * secondsPerYear, 1, massError, enthalpyError, radiogenicError);
    const double deepMoltenSingle =
        runRemeltCase(2'350.0, 100'000.0 * secondsPerYear, 1, massError, enthalpyError, radiogenicError);
    const double deepMoltenTenSteps =
        runRemeltCase(2'350.0, 10'000.0 * secondsPerYear, 10, massError, enthalpyError, radiogenicError);
    requireSimulationCondition(
        failureCount,
        subLockupFraction == 0.0 && justAboveLockupFraction > 0.0 && justAboveLockupFraction < 0.05 &&
            deepMoltenSingle > 0.50 && std::abs(deepMoltenTenSteps - deepMoltenSingle) < 1.0e-12 &&
            massError < 1.0e-13 && enthalpyError < 1.0e-13 && radiogenicError < 1.0e-13,
        "Local crust remelting vanishes at phi <= 0.40, rises smoothly at 0.40+, is semigroup-exact, and conserves "
        "mass/enthalpy/HPE to <1e-13");

    // 2. Post-transport mixture phase check (1,700 K + 2,500 K -> 2,110.9 K -> remelting) + atomic uncoupled rejection
    //    when enthalpy/HPE is non-zero + uncoupled remelt-to-zero -> re-quench cycle.
    auto mixtureCrust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
    const double twoKilometerMass = 2'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    const double coldColumnEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(1'700.0, twoKilometerMass);
    const double hotColumnEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(2'500.0, twoKilometerMass);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = mixtureCrust.cells[cellIndex];
        cell.oceanicBasaltMassPerSquareMeter = twoKilometerMass;
        cell.crustColumnEnthalpyJoulesPerSquareMeter = coldColumnEnthalpy;
        cell.oceanicBasaltRadiogenicMassPerSquareMeter = twoKilometerMass;
        refreshDerivedCrustCellProperties(cell);
        refreshCrustTemperatureAndRadiogenicFlux(cell, 0.0);
    }
    std::vector<double> upperMasses(cellCount, baseUpperMass);
    std::vector<double> upperEnthalpies(cellCount,
                                        computeMantleColumnEnthalpyJoulesPerSquareMeter(1'950.0, baseUpperMass));
    std::vector<double> upperRadiogenic(cellCount, baseUpperMass);
    std::vector<double> lowerRadiogenic(cellCount, baseUpperMass);
    MantleCrustThermalCoupling mixtureCoupling{
        .lowerMantleColumnMassKilogramsPerSquareMeter = baseUpperMass,
        .instantaneousRadiogenicPowerWattsPerKilogram = 0.0,
        .upperMantleColumnMassesKilogramsPerSquareMeter = upperMasses,
        .upperMantleEnthalpiesJoulesPerSquareMeter = upperEnthalpies,
        .upperMantleRadiogenicMassesPerSquareMeter = upperRadiogenic,
        .lowerMantleRadiogenicMassesPerSquareMeter = lowerRadiogenic,
    };
    CrustSubcycleWorkspace mixtureWorkspace{};
    prepareCrustSubcycleWorkspace(mixtureWorkspace, cellCount);
    mixtureWorkspace.upperSpecificEnthalpy.assign(cellCount, upperEnthalpies[0U] / baseUpperMass);
    mixtureWorkspace.upperSpecificRadiogenic.assign(cellCount, 1.0);
    mixtureWorkspace.remainingUpperRadiogenicBudgetKilograms.assign(cellCount, baseUpperMass * cellArea);
    mixtureWorkspace.basaltDeltaKilograms[0U] = twoKilometerMass * cellArea;
    mixtureWorkspace.crustEnthalpyDeltaJoules[0U] = hotColumnEnthalpy * cellArea;
    mixtureWorkspace.basaltRadiogenicDeltaKilograms[0U] = twoKilometerMass * cellArea;
    CrustTransportDeltas mixtureDeltas{
        .basaltDeltaKilograms = mixtureWorkspace.basaltDeltaKilograms,
        .continentalDeltaKilograms = mixtureWorkspace.continentalDeltaKilograms,
        .sedimentDeltaKilograms = mixtureWorkspace.sedimentDeltaKilograms,
        .ageMassDeltaKilogramsSeconds = mixtureWorkspace.ageMassDeltaKilogramsSeconds,
        .plateThermalAgeAreaDeltaSquareMetersSeconds = mixtureWorkspace.plateThermalAgeAreaDeltaSquareMetersSeconds,
        .plateThermalAreaDeltaSquareMeters = mixtureWorkspace.plateThermalAreaDeltaSquareMeters,
        .arcAddedKilograms = mixtureWorkspace.arcAddedKilograms,
        .orogenicContinentalDeltaKilograms = mixtureWorkspace.orogenicContinentalDeltaKilograms,
        .crustEnthalpyDeltaJoules = mixtureWorkspace.crustEnthalpyDeltaJoules,
        .basaltRadiogenicDeltaKilograms = mixtureWorkspace.basaltRadiogenicDeltaKilograms,
        .continentalRadiogenicDeltaKilograms = mixtureWorkspace.continentalRadiogenicDeltaKilograms,
        .sedimentRadiogenicDeltaKilograms = mixtureWorkspace.sedimentRadiogenicDeltaKilograms,
        .upperMantleMassDeltaKilograms = mixtureWorkspace.upperMantleMassDeltaKilograms,
        .upperMantleEnthalpyDeltaJoules = mixtureWorkspace.upperMantleEnthalpyDeltaJoules,
        .upperMantleRadiogenicDeltaKilograms = mixtureWorkspace.upperMantleRadiogenicDeltaKilograms,
        .upperSpecificEnthalpyJoulesPerKilogram = mixtureWorkspace.upperSpecificEnthalpy,
        .upperSpecificRadiogenicRatio = mixtureWorkspace.upperSpecificRadiogenic,
        .remainingUpperRadiogenicBudgetKilograms = mixtureWorkspace.remainingUpperRadiogenicBudgetKilograms,
        .slabCoolingDeltaJoules = mixtureWorkspace.slabCoolingDeltaJoules,
    };
    CrustSubcycleRates mixtureRates{};
    auto mixtureAccumulators = prepareCrustStepRateAccumulators(mixtureWorkspace, cellCount, grid->edges.size());
    double mixtureAvailableMantle = mantleTotalMassKilograms;
    const bool mixtureTriggeredRemelting =
        applyCrustLocalProcessesAndFinalize(*grid, uniformCoolingMagma, mixtureDeltas, 9.80665, 1.0e6 * secondsPerYear,
                                            1.0e6 * secondsPerYear, mixtureAvailableMantle, mixtureCrust,
                                            &mixtureCoupling, mixtureRates, mixtureAccumulators) &&
        mixtureCrust.cells[0U].crustThicknessMeters < 3'500.0 &&
        mixtureRates.basaltToMantleRecycledDeltaKilograms > 0.0;

    const CrustPlanetState rejectionSnapshot = mixtureCrust;
    const bool rejectionAtomic = !advanceCrustEvolutionPlanetState(*grid, uniformCoolingMagma, stagnantPlates, 1'950.0,
                                                                   9.80665, true, 100'000.0 * secondsPerYear,
                                                                   100'000.0 * secondsPerYear, mixtureCrust, nullptr) &&
                                 mixtureCrust.cells[0U].crustColumnEnthalpyJoulesPerSquareMeter ==
                                     rejectionSnapshot.cells[0U].crustColumnEnthalpyJoulesPerSquareMeter;

    auto uncoupledCycleCrust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
    const double sevenKilometerMass = 7'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    double extractedMass = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = uncoupledCycleCrust.cells[cellIndex];
        cell.oceanicBasaltMassPerSquareMeter = sevenKilometerMass;
        cell.crustMeanTemperatureKelvin = 2'450.0;
        refreshDerivedCrustCellProperties(cell);
        extractedMass += sevenKilometerMass * grid->cellAreasSquareMeters[cellIndex];
    }
    uncoupledCycleCrust.massLedger.currentMantleMassKilograms -= extractedMass;
    uncoupledCycleCrust.massLedger.totalOceanicBasaltMassKilograms = extractedMass;
    const bool clearedAfterRemelt =
        advanceCrustEvolutionPlanetState(*grid, uniformCoolingMagma, stagnantPlates, 1'950.0, 9.80665, true,
                                         10.0e6 * secondsPerYear, 10.0e6 * secondsPerYear, uncoupledCycleCrust) &&
        uncoupledCycleCrust.cells[0U].crustThicknessMeters == 0.0 &&
        uncoupledCycleCrust.cells[0U].crustMeanTemperatureKelvin == 0.0;
    const bool requenchAfterRemeltSucceeded =
        advanceCrustEvolutionPlanetState(*grid, uniformCoolingMagma, stagnantPlates, 1'950.0, 9.80665, true,
                                         1.0e6 * secondsPerYear, 11.0e6 * secondsPerYear, uncoupledCycleCrust) &&
        uncoupledCycleCrust.cells[0U].crustThicknessMeters > 500.0;

    // 3. Same-snapshot plate-mask synchronization (Codex Pass 2 P2 #2 + Local Pass 3 P2 #1): when crust evolution
    //    changes the 5 km solid lithosphere mask inside a single substep (either growing up via quench OR melting
    //    bare-mantle lithosphere down via remelted hot crust return), Step 6 re-synchronizes plate ownership cleanly
    //    from committed pre-step identity without leaking superseded Step 5 onset milestones or plate identifiers.
    SecularThermalConfiguration synchronizationConfiguration{
        .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel, .enableMantleConvection = false};
    const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();
    auto interiorConfiguration = synchronizationConfiguration.interiorConfiguration;
    interiorConfiguration.enableRadiogenicDecay = synchronizationConfiguration.enableRadiogenicHeating;
    SecularThermalSubstepWorkspace synchronizationWorkspace(cellCount);

    auto growCrossState = initializeSecularThermalPlanet(synchronizationConfiguration);
    const double subFiveKilometerMass = 4'999.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    for (std::size_t cellIndex = 0U; cellIndex < growCrossState.cells.size(); ++cellIndex) {
        auto& thermalCell = growCrossState.cells[cellIndex];
        auto& crustCell = growCrossState.crust.cells[cellIndex];
        const double upperMass = baseUpperMass - subFiveKilometerMass;
        // 2,030 K (phi_m = 0.282 < 0.30) keeps bare mantle lithosphere < 5 km (~4.74 km) while Stefan quench targets
        // 7 km, so crossing 5 km upward occurs strictly inside advanceCrustEvolution within this single substep.
        const double lowerMass =
            lowerMantleMassFraction * (mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters);
        thermalCell.mantlePotentialTemperatureKelvin = 2'030.0;
        thermalCell.lowerMantlePotentialTemperatureKelvin = 2'030.0;
        thermalCell.mantleMeltFraction = computeMantleMeltFraction(2'030.0);
        thermalCell.surfaceTemperatureKelvin = 400.0;
        thermalCell.upperMantleColumnMassKilogramsPerSquareMeter = upperMass;
        thermalCell.upperMantleRadiogenicMassPerSquareMeter = upperMass;
        thermalCell.upperMantleColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(2'030.0, upperMass);
        thermalCell.lowerMantleColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(2'030.0, lowerMass);
        thermalCell.mantleColumnEnthalpyJoulesPerSquareMeter =
            thermalCell.upperMantleColumnEnthalpyJoulesPerSquareMeter +
            thermalCell.lowerMantleColumnEnthalpyJoulesPerSquareMeter;
        thermalCell.thermalLithosphereThicknessMeters = 4'999.0;
        crustCell.oceanicBasaltMassPerSquareMeter = subFiveKilometerMass;
        crustCell.oceanicBasaltRadiogenicMassPerSquareMeter = subFiveKilometerMass;
        crustCell.crustColumnEnthalpyJoulesPerSquareMeter =
            subFiveKilometerMass * mantleSpecificHeatCapacityJoulesPerKilogramKelvin * 900.0;
        refreshDerivedCrustCellProperties(crustCell);
        refreshCrustTemperatureAndRadiogenicFlux(crustCell, 0.0);
    }
    summarizeCrustPlanetState(*growCrossState.grid, 0.0, growCrossState.crust);
    growCrossState.crust.massLedger.currentMantleMassKilograms =
        mantleTotalMassKilograms - growCrossState.crust.massLedger.totalOceanicBasaltMassKilograms;
    summarizeSecularThermalPlanet(growCrossState, true);
    const double singleSynchronizationStepSeconds = 10'000.0 * secondsPerYear;
    const bool growCrossSynchronized =
        growCrossState.tectonicPlates.activePlateCount == 0U &&
        growCrossState.crust.cells[0U].crustThicknessMeters < 5'000.0 &&
        executeSecularThermalSubstep(growCrossState, singleSynchronizationStepSeconds, singleSynchronizationStepSeconds,
                                     orbitConfiguration, interiorConfiguration, synchronizationWorkspace) &&
        growCrossState.crust.cells[0U].crustThicknessMeters >= 5'000.0 &&
        growCrossState.cells[0U].thermalLithosphereThicknessMeters >= 5'000.0 &&
        growCrossState.tectonicPlates.activePlateCount == 1U &&
        growCrossState.tectonicPlates.cells[0U].plateIdentifier != 0U;

    // Reverse crossing strictly inside advanceCrustEvolution (non-vacuous via control clone with
    // enableCrustEvolution = false): Step 5 sees a convecting solid >= 5 km lithosphere (120 km mafic root near
    // lockup with solid thickness ~5,003 m over 2,046 K mantle and a cooler Y21 laterally varying lower mantle driving
    // horizontal flow) split by a ruptured equatorial fault into 4 moving plates (latching plateTectonicsOnsetAgeYears
    // and incrementing nextPlateIdentifier to 5 on the control); then mafic root delamination inside
    // advanceCrustEvolution reduces solid thickness below 5,000 m (~4,996 m), triggering Step 6 downward
    // re-synchronization that clears plates, damage, and superseded Step 5 milestone/identifier state.
    SecularThermalConfiguration downwardConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel,
                                                      .enableMantleConvection = true};
    auto shrinkCrossState = initializeSecularThermalPlanet(downwardConfiguration);
    shrinkCrossState.cellInsolationWeightFactors.assign(cellCount, 0.25);
    const double lowerMass = lowerMantleMassFraction * (mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters);
    const double moltenBasaltMass = 120'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    for (std::size_t cellIndex = 0U; cellIndex < shrinkCrossState.cells.size(); ++cellIndex) {
        auto& thermalCell = shrinkCrossState.cells[cellIndex];
        auto& crustCell = shrinkCrossState.crust.cells[cellIndex];
        const double upperMass = baseUpperMass - moltenBasaltMass;
        const double cellMantleTemperature = 2'037.90;
        const double cellLowerTemperature =
            1'980.0 + 40.0 * grid->cellDirections[cellIndex].coordinateX * grid->cellDirections[cellIndex].coordinateY;
        thermalCell.mantlePotentialTemperatureKelvin = cellMantleTemperature;
        thermalCell.lowerMantlePotentialTemperatureKelvin = cellLowerTemperature;
        thermalCell.mantleMeltFraction = computeMantleMeltFraction(cellMantleTemperature);
        thermalCell.surfaceTemperatureKelvin = 2'045.0;
        thermalCell.upperMantleColumnMassKilogramsPerSquareMeter = upperMass;
        thermalCell.upperMantleRadiogenicMassPerSquareMeter = upperMass;
        thermalCell.upperMantleColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(cellMantleTemperature, upperMass);
        thermalCell.lowerMantleColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(cellLowerTemperature, lowerMass);
        thermalCell.mantleColumnEnthalpyJoulesPerSquareMeter =
            thermalCell.upperMantleColumnEnthalpyJoulesPerSquareMeter +
            thermalCell.lowerMantleColumnEnthalpyJoulesPerSquareMeter;
        const double startBareFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(
            cellMantleTemperature, 2'045.0, thermalCell.mantleMeltFraction, 9.80665);
        thermalCell.thermalLithosphereThicknessMeters =
            computeThermalLithosphereThicknessMeters(cellMantleTemperature, 2'045.0, startBareFlux, 9.80665);
        crustCell.oceanicBasaltMassPerSquareMeter = moltenBasaltMass;
        crustCell.oceanicBasaltRadiogenicMassPerSquareMeter = moltenBasaltMass;
        crustCell.crustColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(2'169.165, moltenBasaltMass);
        refreshDerivedCrustCellProperties(crustCell);
        refreshCrustTemperatureAndRadiogenicFlux(crustCell, 0.0);
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < grid->edges.size(); ++edgeIndex) {
        const auto& edge = grid->edges[edgeIndex];
        if ((grid->cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
            (grid->cellDirections[edge.secondCellIndex].coordinateY >= 0.0)) {
            shrinkCrossState.tectonicPlates.edges[edgeIndex].damage = 0.95;
        }
    }
    summarizeCrustPlanetState(*shrinkCrossState.grid, 0.0, shrinkCrossState.crust);
    shrinkCrossState.crust.massLedger.currentMantleMassKilograms =
        mantleTotalMassKilograms - shrinkCrossState.crust.massLedger.totalOceanicBasaltMassKilograms;
    summarizeSecularThermalPlanet(shrinkCrossState, true);
    const std::uint32_t initialNextPlateIdentifier = shrinkCrossState.tectonicPlates.nextPlateIdentifier;
    const double downwardCrossingStepSeconds = 3'000.0 * secondsPerYear;
    auto stepFiveControlState = shrinkCrossState;
    stepFiveControlState.configuration.enableCrustEvolution = false;
    const bool stepFiveLatchedMilestone =
        executeSecularThermalSubstep(stepFiveControlState, downwardCrossingStepSeconds, downwardCrossingStepSeconds,
                                     orbitConfiguration, interiorConfiguration, synchronizationWorkspace) &&
        stepFiveControlState.tectonicPlates.activePlateCount >= 2U &&
        stepFiveControlState.tectonicPlates.plateTectonicsOnsetAgeYears.has_value() &&
        stepFiveControlState.tectonicPlates.nextPlateIdentifier > initialNextPlateIdentifier;
    const bool shrinkPreconditionSatisfied = shrinkCrossState.cells[0U].thermalLithosphereThicknessMeters >= 5'000.0 &&
                                             !shrinkCrossState.tectonicPlates.plateTectonicsOnsetAgeYears.has_value();
    const bool shrinkStepped =
        executeSecularThermalSubstep(shrinkCrossState, downwardCrossingStepSeconds, downwardCrossingStepSeconds,
                                     orbitConfiguration, interiorConfiguration, synchronizationWorkspace);
    const bool shrinkCrossSynchronized =
        stepFiveLatchedMilestone && shrinkPreconditionSatisfied && shrinkStepped &&
        shrinkCrossState.cells[0U].thermalLithosphereThicknessMeters < 5'000.0 &&
        shrinkCrossState.tectonicPlates.activePlateCount == 0U &&
        shrinkCrossState.tectonicPlates.cells[0U].plateIdentifier == 0U &&
        shrinkCrossState.tectonicPlates.meanLithosphereDamage == 0.0 &&
        !shrinkCrossState.tectonicPlates.plateTectonicsOnsetAgeYears.has_value() &&
        shrinkCrossState.tectonicPlates.nextPlateIdentifier == initialNextPlateIdentifier;

    requireSimulationCondition(
        failureCount,
        mixtureTriggeredRemelting && rejectionAtomic && clearedAfterRemelt && requenchAfterRemeltSucceeded,
        "Post-transport crust mixture triggers remelting, uncoupled calls with enthalpy/HPE fail atomically, and "
        "remelt-to-zero clears temperature and re-quenches");
    requireSimulationCondition(
        failureCount, growCrossSynchronized,
        "Growing crust across 5 km inside one substep synchronizes plate ownership on the same committed snapshot");
    requireSimulationCondition(
        failureCount, shrinkCrossSynchronized,
        "Downward post-crust 5 km crossing inside one substep clears plates, damage, and superseded Step 5 "
        "milestone/identifier state on the same committed snapshot");
}

} // namespace derivean::simulation::test
