#pragma once
// Cohesive crustal micro-physics test suite (389 lines): shares one coarse SCVT grid and plate/thermal fixture across
// 10 focused independent checks (buoyancy/GPE, braking, rigid cratons, transform basalt, melt-through, mafic-donor
// anatexis + ledger, spreading, quench receipts, and uncoupled oceanic summary).

#include "SimulationTestSupport.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "crust-evolution/fn/ApplyCrustRootDelamination.hpp"
#include "crust-evolution/fn/ApplyGravitationalEdgeSpreading.hpp"
#include "crust-evolution/fn/ApplySurfaceQuenchSolidification.hpp"
#include "crust-evolution/fn/EvaluateCrustBoundaries.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/EvaluateCrustGravitationalPotential.hpp"
#include "crust-evolution/fn/PrepareCrustSubcycleWorkspace.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"
#include "tectonic-plates/fn/EvaluateLithosphereStressAndDamage.hpp"
#include "tectonic-plates/fn/SolvePlateEulerMotion.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::test {

// Cohesive independent unit tests for crustal buoyancy, combined-column Airy gravitational potential,
// collision braking, Lagrangian thickening, pull-apart transform volcanism, melt-through rupture,
// direct mafic-donor anatectic felsic extraction, lateral spreading, primordial quench receipts, and uncoupled summary.
inline void verifyCrustPhysicsRefinements(int& failureCount) {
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
            if (plates.cells[edge.firstCellIndex].plateIdentifier !=
                plates.cells[edge.secondCellIndex].plateIdentifier) {
                plates.edges[edgeIndex].boundaryKind = boundaryKind;
            }
        }
        return plates;
    };

    const auto coldThermal = makeColdThermal(1'500.0);
    const double unitTotalColumnMass =
        secularThermal::mantleTotalMassKilograms / unitGrid->totalSurfaceAreaSquareMeters;
    const double unitBaseUpperMass = secularThermal::upperMantleMassFraction * unitTotalColumnMass;
    const double unitLowerMass = secularThermal::lowerMantleMassFraction * unitTotalColumnMass;
    const std::vector<double> unitLowerRadiogenic(unitGrid->totalCellCount, unitLowerMass);

    // 1. Cloos (1993) 22 km buoyant oceanic plateau, mass-conserved eclogite slab compaction, and exact combined-column
    // Airy GPE (verifying the -0.5 * g * M_crust * alpha * dT_m * h_m overburden cross-term against independent math).
    CrustCellState plateauCell{};
    plateauCell.oceanicBasaltMassPerSquareMeter = 22'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    plateauCell.plateThermalAgeSeconds = 50.0e6 * secondsPerYear;
    CrustCellState oldOceanCell{};
    oldOceanCell.oceanicBasaltMassPerSquareMeter = 7'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    oldOceanCell.plateThermalAgeSeconds = 120.0e6 * secondsPerYear;
    CrustCellState youngRidgeCell{};
    youngRidgeCell.oceanicBasaltMassPerSquareMeter = 7'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    youngRidgeCell.plateThermalAgeSeconds = 2.0e6 * secondsPerYear;
    CrustCellState continentCell{};
    continentCell.continentalFelsicMassPerSquareMeter = 38'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
    continentCell.plateThermalAgeSeconds = 500.0e6 * secondsPerYear;

    const double plateauIncomingBuoyancy =
        computeIncomingColumnSubductionBuoyancyKilogramsPerSquareMeter(plateauCell, 1600.0, 288.0, 9.80665);
    const double oldOceanIncomingBuoyancy =
        computeIncomingColumnSubductionBuoyancyKilogramsPerSquareMeter(oldOceanCell, 1600.0, 288.0, 9.80665);
    const double oldOceanSlabBuoyancy =
        computeSubductedSlabBuoyancyKilogramsPerSquareMeter(oldOceanCell, 1600.0, 288.0);
    const double expectedOldOceanThermal = 0.5 * tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter *
                                           secularThermal::mantleThermalExpansivityPerKelvin * (1600.0 - 288.0) *
                                           computeOceanicThermalLithosphereThicknessMeters(120.0e6 * secondsPerYear);
    const double expectedEclogiteCompaction = oldOceanCell.oceanicBasaltMassPerSquareMeter *
                                              (1.0 - tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter /
                                                         subductedEclogiteDensityKilogramsPerCubicMeter);
    const double gravitationalPotentialContinent =
        computeAiryCompensatedGravitationalPotentialNewtonsPerMeter(continentCell, 1600.0, 288.0, 120'000.0, 9.80665);
    const double gravitationalPotentialRidge =
        computeAiryCompensatedGravitationalPotentialNewtonsPerMeter(youngRidgeCell, 1600.0, 288.0, 60'000.0, 9.80665);
    const double gravitationalPotentialOldOcean =
        computeAiryCompensatedGravitationalPotentialNewtonsPerMeter(oldOceanCell, 1600.0, 288.0, 95'000.0, 9.80665);
    const double continentMass = continentCell.continentalFelsicMassPerSquareMeter;
    const double referenceDensity = tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter;
    const double subCrustThickness = 120'000.0 - 38'000.0;
    const double subCrustDrop = (1600.0 - 288.0) * (subCrustThickness / 120'000.0);
    const double thermalDelta = secularThermal::mantleThermalExpansivityPerKelvin * subCrustDrop;
    // Independent exact two-layer pressure integral I_column - I_reference against a single equal-mass asthenosphere
    // column (Artyushkov 1973; Fleitout & Froidevaux 1982).
    const double crustPressureIntegral = 0.5 * 9.80665 * continentMass * 38'000.0;
    const double subCrustMantleMass = referenceDensity * subCrustThickness * (1.0 + 0.5 * thermalDelta);
    const double mantlePressureIntegral =
        9.80665 * continentMass * subCrustThickness +
        9.80665 * referenceDensity * subCrustThickness * subCrustThickness * (0.5 + thermalDelta / 3.0);
    const double totalColumnMass = continentMass + subCrustMantleMass;
    const double referencePressureIntegral = 0.5 * 9.80665 * (totalColumnMass * totalColumnMass) / referenceDensity;
    const double expectedContinentPotential =
        (crustPressureIntegral + mantlePressureIntegral) - referencePressureIntegral;
    const bool buoyancyAndGravitationalPotentialValid =
        plateauIncomingBuoyancy < 0.0 && oldOceanIncomingBuoyancy > 0.0 &&
        std::abs(oldOceanSlabBuoyancy - (expectedOldOceanThermal + expectedEclogiteCompaction)) < 1.0e-6 &&
        std::abs(gravitationalPotentialContinent - expectedContinentPotential) <=
            1.0e-12 * std::abs(expectedContinentPotential) &&
        gravitationalPotentialContinent > gravitationalPotentialRidge &&
        gravitationalPotentialRidge > gravitationalPotentialOldOcean;

    // 2. Collisional margin braking, rigid non-uniform craton zero thickening, transtensional TransformFault pull-apart
    // basalt, and melt-through damage = 1.0.
    auto forcingPlates = makeTwoHemispherePlates(0.0, tectonicPlates::PlateBoundaryKind::Convergent);
    std::vector<tectonicPlates::PlateEdgeCrustForcing> openForcings(unitGrid->edges.size());
    std::vector<tectonicPlates::PlateEdgeCrustForcing> brakedForcings(unitGrid->edges.size());
    for (std::size_t edgeIndex = 0U; edgeIndex < unitGrid->edges.size(); ++edgeIndex) {
        const auto& edge = unitGrid->edges[edgeIndex];
        const std::uint32_t firstPlate = forcingPlates.cells[edge.firstCellIndex].plateIdentifier;
        const std::uint32_t secondPlate = forcingPlates.cells[edge.secondCellIndex].plateIdentifier;
        if (firstPlate == secondPlate) {
            continue;
        }
        openForcings[edgeIndex] = {
            .expectedFirstPlateIdentifier = firstPlate,
            .expectedSecondPlateIdentifier = secondPlate,
            .subductingSide = -1,
            .slabPullForcePerMeterNewtons = 4.0e12,
        };
        brakedForcings[edgeIndex] = openForcings[edgeIndex];
        brakedForcings[edgeIndex].marginResistanceMultiplier = 4.0;
    }
    auto openPlates = forcingPlates;
    auto brakedPlates = forcingPlates;
    const bool brakingValid =
        tectonicPlates::solvePlateEulerMotionAndBoundaries(*unitGrid, coldThermal, 9.80665, openPlates, openForcings) &&
        tectonicPlates::solvePlateEulerMotionAndBoundaries(*unitGrid, coldThermal, 9.80665, brakedPlates,
                                                           brakedForcings) &&
        brakedPlates.rootMeanSquarePlateSpeedMetersPerSecond > 0.0 &&
        brakedPlates.rootMeanSquarePlateSpeedMetersPerSecond < openPlates.rootMeanSquarePlateSpeedMetersPerSecond;

    auto rotatingPlate = tectonicPlates::initializeTectonicPlatePlanetState(*unitGrid);
    rotatingPlate.activePlateCount = 1U;
    rotatingPlate.plates = {{.plateIdentifier = 1U, .eulerPoleAngularVelocityRadiansPerSecond = {0.0, 2.0e-16, 0.0}}};
    for (auto& plateCell : rotatingPlate.cells) {
        plateCell.plateIdentifier = 1U;
    }
    auto nonUniformCraton = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    double nonUniformTotalMass = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        const double factor = 0.70 + 0.25 * unitGrid->cellDirections[cellIndex].coordinateX;
        auto& cell = nonUniformCraton.cells[cellIndex];
        cell.continentalFelsicMassPerSquareMeter = 30'000.0 * continentalFelsicDensityKilogramsPerCubicMeter * factor;
        cell.lithosphereAgeSeconds = 500.0e6 * secondsPerYear;
        cell.plateThermalAgeSeconds = 500.0e6 * secondsPerYear;
        refreshDerivedCrustCellProperties(cell);
        nonUniformTotalMass += cell.continentalFelsicMassPerSquareMeter * unitGrid->cellAreasSquareMeters[cellIndex];
    }
    nonUniformCraton.massLedger.currentMantleMassKilograms =
        secularThermal::mantleTotalMassKilograms - nonUniformTotalMass;
    summarizeCrustPlanetState(*unitGrid, 500.0e6 * secondsPerYear, nonUniformCraton);
    const bool nonUniformRotated =
        advanceCrustEvolutionPlanetState(*unitGrid, coldThermal, rotatingPlate, 1'500.0, 9.80665, true,
                                         1.0e6 * secondsPerYear, 501.0e6 * secondsPerYear, nonUniformCraton);
    double maximumNonUniformRigidRate = 0.0;
    for (const auto& cell : nonUniformCraton.cells) {
        maximumNonUniformRigidRate =
            std::max(maximumNonUniformRigidRate, std::abs(cell.orogenicThickeningRateMetersPerSecond));
    }

    auto transformPlates = makeTwoHemispherePlates(-1.0e-16, tectonicPlates::PlateBoundaryKind::Transform);
    auto transformCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    double seededTransformBasalt = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        auto& cell = transformCrust.cells[cellIndex];
        cell.oceanicBasaltMassPerSquareMeter = 8'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
        refreshDerivedCrustCellProperties(cell);
        seededTransformBasalt += cell.oceanicBasaltMassPerSquareMeter * unitGrid->cellAreasSquareMeters[cellIndex];
    }
    transformCrust.massLedger.currentMantleMassKilograms -= seededTransformBasalt;
    transformCrust.massLedger.totalOceanicBasaltMassKilograms = seededTransformBasalt;
    const bool transformPullApartValid =
        advanceCrustEvolutionPlanetState(*unitGrid, coldThermal, transformPlates, 1'650.0, 9.80665, true,
                                         1.0e6 * secondsPerYear, 1.0e6 * secondsPerYear, transformCrust) &&
        transformCrust.massLedger.cumulativeMantleToBasaltMassKilograms > 0.0;

    auto meltThroughThermal = makeColdThermal(1'650.0);
    const auto& meltThroughEdge = unitGrid->edges.front();
    meltThroughThermal[meltThroughEdge.firstCellIndex].thermalLithosphereThicknessMeters = 2'000.0;
    meltThroughThermal[meltThroughEdge.secondCellIndex].thermalLithosphereThicknessMeters = 2'000.0;
    auto meltThroughPlates = tectonicPlates::initializeTectonicPlatePlanetState(*unitGrid);
    meltThroughPlates.edges.front().damage = 0.75;
    const bool meltThroughValid =
        tectonicPlates::advanceTectonicPlatePlanetState(*unitGrid, meltThroughThermal, 1'650.0, 9.80665, true, 1.0e13,
                                                        1.0e6, meltThroughPlates) &&
        meltThroughPlates.edges.front().yieldStrengthPascals == 0.0 &&
        meltThroughPlates.edges.front().stressPascals == 0.0 && meltThroughPlates.edges.front().damage == 0.0 &&
        meltThroughPlates.cells[meltThroughEdge.firstCellIndex].plateIdentifier == 0U &&
        meltThroughPlates.cells[meltThroughEdge.secondCellIndex].plateIdentifier == 0U &&
        meltThroughPlates.activePlateCount >= 1U;

    // 3. Direct mafic-donor anatexis over zero-HPE mantle (Rapp et al. 2003), isolated gravitational spreading,
    // 50%-capped primordial quench receipts, and uncoupled summarizeCrustPlanetState oceanic threshold (>= 1.0 m).
    const double cellArea = 2.0e11;
    double delaminationCrustEnthalpy = 1.0e23;
    double delaminationBasaltRadiogenic = 5.0e15;
    double delaminationContinentalMass = 0.0;
    double delaminationContinentalRadiogenic = 0.0;
    double delaminationUpperMass = 1.0e20;
    double delaminationUpperEnthalpy = 2.0e26;
    double delaminationUpperRadiogenic = 0.0; // Zero mantle HPE: felsic melt MUST draw strictly from the mafic root.
    double delaminationSlabCooling = 0.0;
    double delaminationAvailableMantle = 1.0e20;
    double anatecticFelsicAdded = 0.0;
    const double initialDelaminationEnthalpy = delaminationCrustEnthalpy + delaminationUpperEnthalpy;
    const double initialDelaminationRadiogenic = delaminationBasaltRadiogenic;
    const double removedMafic = applyMaficRootAnatecticFelsicExtraction(
        4.0e19, 4.0e19, cellArea, 1.0 / cellArea, 9.80665, 1'700.0, 1.0e14, true,
        delaminationUpperEnthalpy / delaminationUpperMass, delaminationAvailableMantle, delaminationContinentalMass,
        delaminationCrustEnthalpy, delaminationBasaltRadiogenic, delaminationContinentalRadiogenic,
        delaminationUpperMass, delaminationUpperEnthalpy, delaminationUpperRadiogenic, delaminationSlabCooling,
        anatecticFelsicAdded, 1.0);
    const bool delaminationAndAnatexisConserved =
        removedMafic > 0.0 && anatecticFelsicAdded > 0.0 && delaminationContinentalRadiogenic > 0.0 &&
        std::abs((delaminationCrustEnthalpy + delaminationUpperEnthalpy) - initialDelaminationEnthalpy) <=
            1.0e-13 * initialDelaminationEnthalpy &&
        std::abs((delaminationBasaltRadiogenic + delaminationContinentalRadiogenic + delaminationUpperRadiogenic) -
                 initialDelaminationRadiogenic) <= 1.0e-13 * initialDelaminationRadiogenic;

    // End-to-end mafic-root anatexis ledger check: juvenile felsic melt stays inside crust (0 mantle->continental
    // exchange) while only the dense mafic restite increments basalt->mantle recycling.
    auto anatexisLedgerCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    const double thickBasaltMass = 45'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    for (auto& cell : anatexisLedgerCrust.cells) {
        cell.oceanicBasaltMassPerSquareMeter = thickBasaltMass;
        cell.crustMeanTemperatureKelvin = 1'250.0;
        refreshDerivedCrustCellProperties(cell);
    }
    summarizeCrustPlanetState(*unitGrid, 0.0, anatexisLedgerCrust);
    const double initialPlanetBasaltKilograms = anatexisLedgerCrust.massLedger.totalOceanicBasaltMassKilograms;
    anatexisLedgerCrust.massLedger.currentMantleMassKilograms -= initialPlanetBasaltKilograms;
    const auto hotAnatexisThermal = makeColdThermal(1'600.0);
    const auto stationaryPlates = makeTwoHemispherePlates(0.0, tectonicPlates::PlateBoundaryKind::Interior);
    const bool anatexisStepSucceeded =
        advanceCrustEvolutionPlanetState(*unitGrid, hotAnatexisThermal, stationaryPlates, 1'600.0, 9.80665, true,
                                         1.0e6 * secondsPerYear, 1.0e6 * secondsPerYear, anatexisLedgerCrust);
    const double basaltRemovedKilograms =
        initialPlanetBasaltKilograms - anatexisLedgerCrust.massLedger.totalOceanicBasaltMassKilograms;
    const double felsicProducedKilograms = anatexisLedgerCrust.massLedger.totalContinentalFelsicMassKilograms;
    const double expectedRestiteKilograms = basaltRemovedKilograms - felsicProducedKilograms;
    const bool anatexisLedgerDirectionalExact =
        anatexisStepSucceeded && felsicProducedKilograms > 0.0 && expectedRestiteKilograms > 0.0 &&
        anatexisLedgerCrust.massLedger.cumulativeMantleToContinentalMassKilograms == 0.0 &&
        std::abs(anatexisLedgerCrust.massLedger.cumulativeBasaltToMantleRecycledMassKilograms -
                 expectedRestiteKilograms) <= 1.0e-12 * expectedRestiteKilograms;

    CrustSubcycleWorkspace spreadWorkspace{};
    prepareCrustSubcycleWorkspace(spreadWorkspace, unitGrid->totalCellCount);
    spreadWorkspace.upperSpecificEnthalpy.assign(unitGrid->totalCellCount, 1.5e6);
    spreadWorkspace.crustSpecificEnthalpy.assign(unitGrid->totalCellCount, 0.7e6);
    auto spreadBuffers = makeCrustThermalExchangeBuffers(spreadWorkspace, true);
    auto spreadTestCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    const auto& spreadEdge = unitGrid->edges.front();
    applyGravitationalEdgeSpreading(
        *unitGrid, spreadEdge, spreadTestCrust, 55'000.0, 30'000.0, orogenicLateralSpreadingThresholdMeters,
        continentalFelsicDensityKilogramsPerCubicMeter, 1.0, 0.06, 1.0e13, true,
        spreadWorkspace.continentalDeltaKilograms, &spreadWorkspace.orogenicContinentalDeltaKilograms,
        spreadWorkspace.ageMassDeltaKilogramsSeconds, spreadBuffers);
    const double movedOut = -spreadWorkspace.continentalDeltaKilograms[spreadEdge.firstCellIndex];
    const double movedIn = spreadWorkspace.continentalDeltaKilograms[spreadEdge.secondCellIndex];
    const bool isolatedSpreadConserved =
        movedOut > 0.0 && std::abs(movedOut - movedIn) <= 1.0e-12 * movedOut &&
        std::abs(spreadWorkspace.crustEnthalpyDeltaJoules[spreadEdge.firstCellIndex] +
                 spreadWorkspace.crustEnthalpyDeltaJoules[spreadEdge.secondCellIndex]) <=
            1.0e-12 * std::abs(spreadWorkspace.crustEnthalpyDeltaJoules[spreadEdge.firstCellIndex]);

    std::vector<double> quenchUpperMass(unitGrid->totalCellCount, unitBaseUpperMass);
    std::vector<double> quenchUpperEnthalpy(unitGrid->totalCellCount, 0.0);
    std::vector<double> quenchUpperRadiogenic(unitGrid->totalCellCount, unitBaseUpperMass);
    quenchUpperMass[0U] = 2'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    quenchUpperRadiogenic[0U] = quenchUpperMass[0U];
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        quenchUpperEnthalpy[cellIndex] =
            secularThermal::computeMantleColumnEnthalpyJoulesPerSquareMeter(2'150.0, quenchUpperMass[cellIndex]);
    }
    const double initialQuenchUpperMassFirst = quenchUpperMass[0U];
    const double initialQuenchEnthalpyFirst = quenchUpperEnthalpy[0U];
    const double initialQuenchRadiogenicFirst = quenchUpperRadiogenic[0U];
    auto hotLockupThermal = makeColdThermal(2'150.0);
    for (auto& thermalCell : hotLockupThermal) {
        thermalCell.mantleMeltFraction = secularThermal::computeMantleMeltFraction(2'150.0);
        thermalCell.geothermalHeatFluxWattsPerSquareMeter = 100.0;
        thermalCell.mantleToCrustHeatFluxWattsPerSquareMeter = 100.0;
    }
    const double cellAreaFirst = unitGrid->cellAreasSquareMeters[0U];
    const double inverseAreaFirst = unitGrid->cellInverseAreasPerSquareMeter[0U];
    double quenchAvailableMantle = secularThermal::mantleTotalMassKilograms;
    double newBasaltFirst = 0.0;
    double newCrustEnthalpyFirst = 0.0;
    double newBasaltRadiogenicFirst = 0.0;
    double newUpperMassFirst = initialQuenchUpperMassFirst * cellAreaFirst;
    double newUpperEnthalpyFirst = initialQuenchEnthalpyFirst * cellAreaFirst;
    double newUpperRadiogenicFirst = initialQuenchRadiogenicFirst * cellAreaFirst;
    const double quenchedFirstKilograms = applyLocalSurfaceQuenchSolidification(
        hotLockupThermal[0U], 0.0, 0.0, cellAreaFirst, inverseAreaFirst, 50.0e6 * secondsPerYear, true,
        quenchAvailableMantle, newBasaltFirst, 0.0, 0.0, newCrustEnthalpyFirst, newBasaltRadiogenicFirst,
        newUpperMassFirst, newUpperEnthalpyFirst, newUpperRadiogenicFirst);
    double secondCellBasalt = 0.0;
    double secondCellEnthalpy = 0.0;
    double secondCellRadiogenic = 0.0;
    double secondUpperMass = unitBaseUpperMass * unitGrid->cellAreasSquareMeters[1U];
    double secondUpperEnthalpy = quenchUpperEnthalpy[1U] * unitGrid->cellAreasSquareMeters[1U];
    double secondUpperRadiogenic = unitBaseUpperMass * unitGrid->cellAreasSquareMeters[1U];
    const double quenchedSecondKilograms = applyLocalSurfaceQuenchSolidification(
        hotLockupThermal[1U], 0.0, 0.0, unitGrid->cellAreasSquareMeters[1U],
        unitGrid->cellInverseAreasPerSquareMeter[1U], 50.0e6 * secondsPerYear, true, quenchAvailableMantle,
        secondCellBasalt, 0.0, 0.0, secondCellEnthalpy, secondCellRadiogenic, secondUpperMass, secondUpperEnthalpy,
        secondUpperRadiogenic);
    const double secondThicknessMeters =
        (secondCellBasalt * unitGrid->cellInverseAreasPerSquareMeter[1U]) / oceanicBasaltDensityKilogramsPerCubicMeter;
    const bool quenchCapAndReceiptsValid =
        quenchedFirstKilograms > 0.0 && quenchedSecondKilograms > 0.0 &&
        std::abs((newBasaltFirst * inverseAreaFirst) - 0.5 * initialQuenchUpperMassFirst) <=
            1.0e-12 * initialQuenchUpperMassFirst &&
        std::abs(((newUpperMassFirst + newBasaltFirst) * inverseAreaFirst) - initialQuenchUpperMassFirst) <=
            1.0e-13 * initialQuenchUpperMassFirst &&
        std::abs(((newUpperEnthalpyFirst + newCrustEnthalpyFirst) * inverseAreaFirst) - initialQuenchEnthalpyFirst) <=
            1.0e-13 * initialQuenchEnthalpyFirst &&
        std::abs(((newUpperRadiogenicFirst + newBasaltRadiogenicFirst) * inverseAreaFirst) -
                 initialQuenchRadiogenicFirst) <= 1.0e-13 * initialQuenchRadiogenicFirst &&
        secondThicknessMeters <= modernMidOceanRidgeCrustThicknessMeters + 1.0e-6;

    // Uncoupled oceanic crust summary (crustMeanTemperatureKelvin == 0.0) includes >= 1 m basalt and excludes 0.99 m.
    auto uncoupledSummaryCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    uncoupledSummaryCrust.cells[0U].oceanicBasaltMassPerSquareMeter = 0.99 * oceanicBasaltDensityKilogramsPerCubicMeter;
    uncoupledSummaryCrust.cells[0U].lithosphereAgeSeconds = 5.0e6 * secondsPerYear;
    refreshDerivedCrustCellProperties(uncoupledSummaryCrust.cells[0U]);
    uncoupledSummaryCrust.cells[1U].oceanicBasaltMassPerSquareMeter =
        8'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    uncoupledSummaryCrust.cells[1U].lithosphereAgeSeconds = 60.0e6 * secondsPerYear;
    refreshDerivedCrustCellProperties(uncoupledSummaryCrust.cells[1U]);
    summarizeCrustPlanetState(*unitGrid, 60.0e6 * secondsPerYear, uncoupledSummaryCrust);
    const bool uncoupledOceanicSummaryValid =
        std::abs(uncoupledSummaryCrust.meanOceanicCrustThicknessMeters - 8'000.0) < 1.0e-6 &&
        std::abs(uncoupledSummaryCrust.meanOceanicCrustAgeYears - 60.0e6) < 1.0;

    requireSimulationCondition(
        failureCount,
        buoyancyAndGravitationalPotentialValid && brakingValid && nonUniformRotated &&
            maximumNonUniformRigidRate < 1.0e-18 && transformPullApartValid && meltThroughValid &&
            delaminationAndAnatexisConserved && anatexisLedgerDirectionalExact && isolatedSpreadConserved &&
            quenchCapAndReceiptsValid && uncoupledOceanicSummaryValid,
        "Cloos 22 km plateau buoyancy, eclogite compaction, combined Airy GPE cross-term, collision braking, "
        "non-uniform craton zero thickening, pull-apart transform basalt, melt-through damage, direct mafic-donor "
        "anatexis, spreading, 50%-capped quench receipts, and uncoupled oceanic summary all hold");
}

} // namespace derivean::simulation::test
