// Cohesive quantitative verification suite for subduction, orogeny, foreland flexure, and magmatism (1,623 lines).
#include "SimulationTestSupport.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"
#include "column-tectonics/fn/PropagateBackArcWeakening.hpp"
#include "column-tectonics/fn/RefreshSubcycleWaterLoadedElevation.hpp"
#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/PlanetColumnInitialization.hpp"
#include "planet-columns/fn/SphericalSeedFields.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace {

void configureThermalColumnState(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                 double surfaceTemperatureKelvin, double mantleTemperatureKelvin,
                                 double crustTemperatureKelvin, double lithosphereMeters, double basaltMeters,
                                 double felsicMeters, double cratonicKeelMeters) noexcept {
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const double areaSquareMeters = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    columns.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
    columns.mantleTemperatureKelvin[cellIndex] = mantleTemperatureKelvin;
    columns.crustTemperatureKelvin[cellIndex] = crustTemperatureKelvin;
    columns.surfaceLiquidFraction[cellIndex] = 0.0;
    columns.lithosphereThicknessMeters[cellIndex] = lithosphereMeters;
    columns.basaltThicknessMeters[cellIndex] = basaltMeters;
    columns.felsicThicknessMeters[cellIndex] = felsicMeters;
    columns.basaltMassKilograms[cellIndex] = basaltMeters * basaltDensity * areaSquareMeters;
    columns.felsicMassKilograms[cellIndex] = felsicMeters * felsicDensity * areaSquareMeters;
    columns.cratonicKeelThicknessMeters[cellIndex] = cratonicKeelMeters;
    planetColumns::seedColumnStratigraphyFromBulkScalars(columns, cellIndex);
    const double crustMassKilograms = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex] +
                                      columns.surfaceIronMassKilograms[cellIndex];
    const double felsicFraction =
        crustMassKilograms > 0.0 ? (columns.felsicMassKilograms[cellIndex] / crustMassKilograms) : 0.0;
    columns.crustInternalEnergyJoules[cellIndex] =
        crustMassKilograms *
        planetColumns::crustSpecificEnthalpyJoulesPerKilogram(crustTemperatureKelvin, felsicFraction);
    columns.mantleInternalEnergyJoules[cellIndex] =
        columns.mantleMassKilograms[cellIndex] *
        planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(mantleTemperatureKelvin);
    columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] = crustMassKilograms / areaSquareMeters;
    columns.slabPullLoadKilogramsPerSquareMeter[cellIndex] =
        columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(columns, cellIndex);
}

[[nodiscard]] bool doubleVectorsBitwiseIdentical(const std::vector<double>& firstVector,
                                                 const std::vector<double>& secondVector) noexcept {
    if (firstVector.size() != secondVector.size()) {
        return false;
    }
    return firstVector.empty() ||
           std::memcmp(firstVector.data(), secondVector.data(), firstVector.size() * sizeof(double)) == 0;
}

void checkOneSidedEdgeSubductionAndOceanicGuard(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 4U;
    parameters.seed = 0U;
    parameters.mixingAmplitude = 0.0;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Task 1 convergent margin fixture initializes");
    if (!columns) {
        return;
    }

    const auto& grid = *columns->grid;
    const std::uint32_t cellCount = columns->columnCount();
    const std::size_t edgeCount = columns->edgeCount();
    const double convergentSpeedMetersPerSecond = 0.05 / chronology::secondsPerJulianYear;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool isContinent = grid.cellDirections[cellIndex].coordinateX >= 0.0;
        configureThermalColumnState(*columns, cellIndex, 280.0, 1600.0, 520.0, isContinent ? 140'000.0 : 80'000.0,
                                    7'000.0, isContinent ? 35'000.0 : 0.0, isContinent ? 80'000.0 : 0.0);
        columns->brittleDamage[cellIndex] = 0.85;
    }
    planetColumns::computeColumnIsostasy(*columns);

    std::vector<double> edgeNormalVelocity(edgeCount, 0.0);
    std::vector<double> edgeConvergence(edgeCount, 0.0);
    std::vector<double> edgeYield(edgeCount, 0.0);
    std::vector<std::uint8_t> isTrenchOceanCell(cellCount, 0U);
    std::vector<std::uint8_t> isMarginContinentCell(cellCount, 0U);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const bool firstContinent = grid.cellDirections[edge.firstCellIndex].coordinateX >= 0.0;
        const bool secondContinent = grid.cellDirections[edge.secondCellIndex].coordinateX >= 0.0;
        if (firstContinent == secondContinent) {
            continue;
        }
        const bool firstIsOcean = !firstContinent;
        edgeNormalVelocity[edgeIndex] =
            firstIsOcean ? (0.5 * convergentSpeedMetersPerSecond) : (-0.5 * convergentSpeedMetersPerSecond);
        edgeConvergence[edgeIndex] = convergentSpeedMetersPerSecond;
        edgeYield[edgeIndex] = 0.85;
        if (firstIsOcean) {
            isTrenchOceanCell[edge.firstCellIndex] = 1U;
            isMarginContinentCell[edge.secondCellIndex] = 1U;
        } else {
            isTrenchOceanCell[edge.secondCellIndex] = 1U;
            isMarginContinentCell[edge.firstCellIndex] = 1U;
        }
    }

    const auto balanceBefore = planetColumns::computePlanetColumnBalance(*columns);
    columnTectonics::ColumnTectonicsStepSummary summary{};
    columnTectonics::advectAndDifferentiateCrustalColumns(
        *columns, edgeNormalVelocity, 5.0e6 * chronology::secondsPerJulianYear, 10U, summary, nullptr, {}, nullptr,
        chronology::planetGenerationEnd.epochSeconds, edgeConvergence, edgeYield);
    const auto balanceAfter = planetColumns::computePlanetColumnBalance(*columns);

    double maximumTrenchOceanBasaltMeters = 0.0;
    double maximumMarginContinentBasaltMeters = 0.0;
    double maximumTrenchLithosphereMeters = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (isTrenchOceanCell[cellIndex] != 0U) {
            maximumTrenchOceanBasaltMeters =
                std::max(maximumTrenchOceanBasaltMeters, columns->basaltThicknessMeters[cellIndex]);
            maximumTrenchLithosphereMeters =
                std::max(maximumTrenchLithosphereMeters, columns->lithosphereThicknessMeters[cellIndex]);
        }
        if (isMarginContinentCell[cellIndex] != 0U) {
            maximumMarginContinentBasaltMeters =
                std::max(maximumMarginContinentBasaltMeters, columns->basaltThicknessMeters[cellIndex]);
        }
    }
    const double relativeMassDrift = std::abs(balanceAfter.totalMassKilograms - balanceBefore.totalMassKilograms) /
                                     std::max(balanceBefore.totalMassKilograms, 1.0);
    const double relativeEnergyDrift = std::abs(balanceAfter.totalEnergyJoules - balanceBefore.totalEnergyJoules) /
                                       std::max(std::abs(balanceBefore.totalEnergyJoules), 1.0);
    if (currentTest.verbose) {
        std::printf("  [Task 1 edge subduction] subductedBasalt=%.3e kg maxOceanBasalt=%.1f m maxContBasalt=%.1f m "
                    "maxTrenchHL=%.1f m massDrift=%.2e energyDrift=%.2e\n",
                    summary.subductedBasaltRecycledKilograms, maximumTrenchOceanBasaltMeters,
                    maximumMarginContinentBasaltMeters, maximumTrenchLithosphereMeters, relativeMassDrift,
                    relativeEnergyDrift);
    }
    requireSimulationCondition(
        failures,
        summary.subductedBasaltRecycledKilograms > 1.0e18 && maximumTrenchOceanBasaltMeters < 9'000.0 &&
            maximumMarginContinentBasaltMeters <= 7'500.0 && maximumTrenchLithosphereMeters <= 80'500.0 &&
            relativeMassDrift < 1.0e-13 && relativeEnergyDrift < 1.0e-13,
        "Convergent ocean-continent edge subducts oceanic basalt & H_L cleanly without trench mound pileup or "
        "continental basalt climbing");

    // Immobile intact 14 km oceanic plateau (brittleDamage == 0) must retain 100% basalt, and felsic >= 2.5 km guard
    // must protect continental felsic crust from slabLoadCoupling subduction recycling.
    auto guardColumns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, guardColumns.has_value(), "Task 1 guard fixture initializes");
    if (!guardColumns) {
        return;
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < guardColumns->columnCount(); ++cellIndex) {
        configureThermalColumnState(*guardColumns, cellIndex, 280.0, 1600.0, 520.0, 80'000.0, 7'000.0, 0.0, 0.0);
        guardColumns->brittleDamage[cellIndex] = 0.0;
    }
    // Cell 0: immobile intact 14 km plateau (damage == 0).
    configureThermalColumnState(*guardColumns, 0U, 280.0, 1600.0, 520.0, 80'000.0, 14'000.0, 0.0, 0.0);
    guardColumns->brittleDamage[0U] = 0.0;
    // Cell 1: damaged oceanic column with 3.0 km felsic (>= 2.5 km guard) + forced slabPullLoad > 0.
    configureThermalColumnState(*guardColumns, 1U, 280.0, 1600.0, 520.0, 100'000.0, 14'000.0, 3'000.0, 0.0);
    guardColumns->brittleDamage[1U] = 0.80;
    guardColumns->slabPullLoadKilogramsPerSquareMeter[1U] = 2.0e6;
    // Cell 2: damaged oceanic column with 1.0 km pelagic veneer (< 2.5 km guard) + slabPullLoad > 0.
    configureThermalColumnState(*guardColumns, 2U, 280.0, 1600.0, 520.0, 100'000.0, 14'000.0, 1'000.0, 0.0);
    guardColumns->brittleDamage[2U] = 0.80;
    guardColumns->slabPullLoadKilogramsPerSquareMeter[2U] = 2.0e6;

    const double intactBasaltBefore = guardColumns->basaltMassKilograms[0U];
    const double guardedFelsicBefore = guardColumns->felsicMassKilograms[1U];
    const double pelagicFelsicBefore = guardColumns->felsicMassKilograms[2U];
    columnTectonics::CrustalDifferentiationWorkspace differentiationWorkspace{};
    columnTectonics::ColumnTectonicsStepSummary guardSummary{};
    columnTectonics::differentiateCrustalColumnsSubstep(*guardColumns, 0.0, 0.5, differentiationWorkspace, guardSummary,
                                                        nullptr, nullptr, 0.0, 0.0);
    requireSimulationCondition(
        failures,
        guardColumns->basaltMassKilograms[0U] == intactBasaltBefore &&
            guardColumns->felsicMassKilograms[1U] == guardedFelsicBefore &&
            guardColumns->felsicMassKilograms[2U] < pelagicFelsicBefore,
        "Intact 14 km plateau retains 100% basalt and felsic >= 2.5 km guard blocks felsic subduction recycling while "
        "< 2.5 km pelagic veneer subducts");
}

void checkBackArcSofteningAndHydrousGeodesicArcs(int& failures) {
    // 2A. Hydrous/thermal overriding back-arc softening propagates ~180-350 km geodesically behind ACTIVE damaged
    //     trenches onto L5 continent-continent edges while leaving undamaged mature Atlantic-style passive margins
    //     (85 km old ocean, brittleDamage == 0) and deep craton interiors strictly unsoftened; L6 geodesic tie-breaking
    //     selects the true nearest trench midpoint without slot-order bias on ring-2/3 cells.
    planetColumns::PlanetParameters levelFiveParameters{};
    levelFiveParameters.subdivisionLevel = 5U;
    levelFiveParameters.seed = 0U;
    levelFiveParameters.mixingAmplitude = 0.0;
    auto activeMargin = planetEvolution::initializePlanetColumns(levelFiveParameters);
    auto undamagedMatureMargin = planetEvolution::initializePlanetColumns(levelFiveParameters);
    auto passiveMargin = planetEvolution::initializePlanetColumns(levelFiveParameters);
    requireSimulationCondition(
        failures, activeMargin.has_value() && undamagedMatureMargin.has_value() && passiveMargin.has_value(),
        "Task 2A L5 back-arc fixtures initialize");
    if (!activeMargin || !undamagedMatureMargin || !passiveMargin) {
        return;
    }

    const auto& gridFive = *activeMargin->grid;
    const std::uint32_t cellCountFive = activeMargin->columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCountFive; ++cellIndex) {
        const double coordinateX = gridFive.cellDirections[cellIndex].coordinateX;
        const bool isContinent = coordinateX >= 0.0;
        configureThermalColumnState(*activeMargin, cellIndex, 280.0, 1600.0, 520.0, isContinent ? 160'000.0 : 85'000.0,
                                    7'000.0, isContinent ? 35'000.0 : 0.0, isContinent ? 110'000.0 : 0.0);
        configureThermalColumnState(*undamagedMatureMargin, cellIndex, 280.0, 1600.0, 520.0,
                                    isContinent ? 160'000.0 : 85'000.0, 7'000.0, isContinent ? 35'000.0 : 0.0,
                                    isContinent ? 110'000.0 : 0.0);
        configureThermalColumnState(*passiveMargin, cellIndex, 280.0, 1600.0, 520.0, isContinent ? 160'000.0 : 18'000.0,
                                    7'000.0, isContinent ? 35'000.0 : 0.0, isContinent ? 110'000.0 : 0.0);
    }
    // Damage strictly the active ocean-continent trench edge endpoints (brittleDamage = 0.50) so all interior
    // continent-continent edges stay undamaged (0.0) and softening in 100-320 km comes purely from back-arc
    // propagation, whereas undamagedMatureMargin has 0.0 damage everywhere (Atlantic-style passive margin).
    for (const auto& edge : gridFive.edges) {
        const bool firstContinent = gridFive.cellDirections[edge.firstCellIndex].coordinateX >= 0.0;
        const bool secondContinent = gridFive.cellDirections[edge.secondCellIndex].coordinateX >= 0.0;
        if (firstContinent != secondContinent) {
            activeMargin->brittleDamage[edge.firstCellIndex] = 0.50;
            activeMargin->brittleDamage[edge.secondCellIndex] = 0.50;
        }
    }

    auto evaluateRheology = [](const planetColumns::PlanetColumns& state) {
        columnTectonics::PlateVelocityWorkspace workspace{};
        const std::uint32_t cells = state.columnCount();
        workspace.cellSolidFraction.assign(cells, 1.0);
        workspace.cellBrittleThickness.assign(cells, 25'000.0);
        workspace.columnGravitationalPotentialEnergyStiffness.assign(cells, 0.0);
        columnTectonics::detail::evaluateStaticPlateEdgeRheology(state, 1.0, 1600.0, 256U, workspace, nullptr);
        return workspace;
    };
    const auto activeWorkspace = evaluateRheology(*activeMargin);
    const auto undamagedMatureWorkspace = evaluateRheology(*undamagedMatureMargin);
    const auto passiveWorkspace = evaluateRheology(*passiveMargin);

    std::uint32_t softenedBackArcContinentEdgeCount = 0U;
    std::uint32_t softenedUndamagedMatureInteriorEdgeCount = 0U;
    std::uint32_t softenedMatureMarginInitiationEdgeCount = 0U;
    double minimumBackArcYieldRatio = 1.0;
    double maximumDeepInteriorYieldDifference = 0.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < gridFive.edges.size(); ++edgeIndex) {
        const auto& edge = gridFive.edges[edgeIndex];
        const double firstX = gridFive.cellDirections[edge.firstCellIndex].coordinateX;
        const double secondX = gridFive.cellDirections[edge.secondCellIndex].coordinateX;
        const bool isMarginEdge = (firstX >= 0.0) != (secondX >= 0.0);
        if (isMarginEdge) {
            if (undamagedMatureWorkspace.staticEdgeRheology[edgeIndex].damagedViscosityPascalSeconds <
                passiveWorkspace.staticEdgeRheology[edgeIndex].damagedViscosityPascalSeconds) {
                ++softenedMatureMarginInitiationEdgeCount;
            }
            continue;
        }
        if (!(firstX >= 0.0 && secondX >= 0.0)) {
            continue;
        }
        const double meanDistanceFromTrenchMeters =
            gridFive.planetRadiusMeters * std::asin(std::clamp(0.5 * (firstX + secondX), 0.0, 1.0));
        const double activeYield = activeWorkspace.staticEdgeRheology[edgeIndex].yieldStressPascals;
        const double undamagedMatureYield = undamagedMatureWorkspace.staticEdgeRheology[edgeIndex].yieldStressPascals;
        const double passiveYield = passiveWorkspace.staticEdgeRheology[edgeIndex].yieldStressPascals;
        const double activeViscosity = activeWorkspace.staticEdgeRheology[edgeIndex].damagedViscosityPascalSeconds;
        const double undamagedMatureViscosity =
            undamagedMatureWorkspace.staticEdgeRheology[edgeIndex].damagedViscosityPascalSeconds;
        const double passiveViscosity = passiveWorkspace.staticEdgeRheology[edgeIndex].damagedViscosityPascalSeconds;
        if (undamagedMatureYield < passiveYield - 1.0e-6 || undamagedMatureViscosity < passiveViscosity - 1.0e-6) {
            ++softenedUndamagedMatureInteriorEdgeCount;
        }
        const double edgePairDamage = planetColumns::evaluatePairEdgeDamage(
            activeMargin->brittleDamage[edge.firstCellIndex], activeMargin->brittleDamage[edge.secondCellIndex]);
        if (meanDistanceFromTrenchMeters > 100'000.0 && meanDistanceFromTrenchMeters < 320'000.0 &&
            edgePairDamage == 0.0 && activeYield < passiveYield && activeViscosity < passiveViscosity) {
            ++softenedBackArcContinentEdgeCount;
            minimumBackArcYieldRatio = std::min(minimumBackArcYieldRatio, activeYield / std::max(passiveYield, 1.0));
        }
        if (meanDistanceFromTrenchMeters > 600'000.0) {
            maximumDeepInteriorYieldDifference =
                std::max(maximumDeepInteriorYieldDifference, std::abs(activeYield - passiveYield));
        }
    }
    if (currentTest.verbose) {
        std::printf("  [Task 2A back-arc L5] activeSoftened=%u minYieldRatio=%.3f undamagedPassiveInterior=%u "
                    "matureMarginInit=%u deepInteriorDiff=%.2e Pa\n",
                    softenedBackArcContinentEdgeCount, minimumBackArcYieldRatio,
                    softenedUndamagedMatureInteriorEdgeCount, softenedMatureMarginInitiationEdgeCount,
                    maximumDeepInteriorYieldDifference);
    }
    requireSimulationCondition(
        failures,
        softenedBackArcContinentEdgeCount > 10U && minimumBackArcYieldRatio < 0.85 &&
            softenedUndamagedMatureInteriorEdgeCount == 0U && softenedMatureMarginInitiationEdgeCount > 10U &&
            maximumDeepInteriorYieldDifference < 1.0e-6,
        "Back-arc hydrous/thermal softening weakens undamaged continent-continent edges 150-350 km behind active "
        "damaged trenches while leaving undamaged mature passive-margin interiors (0 edges) and deep cratons "
        "unsoftened");

    // Verify L6 multi-hop geodesic distance tie-breaking inside the <= 180 km plateau eliminates slot-order bias on
    // ring-2/3 overriding cells by comparing against exact nearest-trench-midpoint geodesic distance.
    planetColumns::PlanetParameters levelSixTieParameters{};
    levelSixTieParameters.subdivisionLevel = 6U;
    levelSixTieParameters.seed = 0U;
    levelSixTieParameters.mixingAmplitude = 0.0;
    auto levelSixBackArc = planetEvolution::initializePlanetColumns(levelSixTieParameters);
    requireSimulationCondition(failures, levelSixBackArc.has_value(), "Task 2A L6 tie-breaking fixture initializes");
    if (levelSixBackArc) {
        const auto& gridSix = *levelSixBackArc->grid;
        const std::uint32_t cellCountSix = levelSixBackArc->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCountSix; ++cellIndex) {
            const double coordinateX = gridSix.cellDirections[cellIndex].coordinateX;
            const bool isContinent = coordinateX >= 0.0;
            configureThermalColumnState(*levelSixBackArc, cellIndex, 280.0, 1600.0, 520.0,
                                        isContinent ? 160'000.0 : 85'000.0, 7'000.0, isContinent ? 35'000.0 : 0.0,
                                        isContinent ? 110'000.0 : 0.0);
        }
        for (const auto& edge : gridSix.edges) {
            const bool firstContinent = gridSix.cellDirections[edge.firstCellIndex].coordinateX >= 0.0;
            const bool secondContinent = gridSix.cellDirections[edge.secondCellIndex].coordinateX >= 0.0;
            if (firstContinent != secondContinent) {
                levelSixBackArc->brittleDamage[edge.firstCellIndex] = 0.50;
                levelSixBackArc->brittleDamage[edge.secondCellIndex] = 0.50;
            }
        }
        const auto compactGeometrySix = planetColumns::acquireCompactColumnGridGeometry(gridSix);
        columnTectonics::PlateVelocityWorkspace workspaceSix{};
        const bool hasActiveTrenchSix = columnTectonics::detail::propagateOverridingBackArcWeakening(
            *levelSixBackArc, *compactGeometrySix, workspaceSix, nullptr);

        // Permute neighbor slot order (reverse every cell's incident neighbor list) and verify exact bitwise
        // invariance across all 40,962 L6 cells (zero slot-order tie-breaking bias inside <= 180 km or ring-2/3).
        auto reversedGeometrySix = *compactGeometrySix;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCountSix; ++cellIndex) {
            const std::uint8_t neighborCount = gridSix.cellPolygonVertexCounts[cellIndex];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
            std::reverse(reversedGeometrySix.cellIncidentNeighbors.begin() + static_cast<std::ptrdiff_t>(baseSlot),
                         reversedGeometrySix.cellIncidentNeighbors.begin() +
                             static_cast<std::ptrdiff_t>(baseSlot + neighborCount));
        }
        columnTectonics::PlateVelocityWorkspace reversedWorkspaceSix{};
        const bool hasReversedActiveTrenchSix = columnTectonics::detail::propagateOverridingBackArcWeakening(
            *levelSixBackArc, reversedGeometrySix, reversedWorkspaceSix, nullptr);
        double maximumSlotPermutationDifference = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCountSix; ++cellIndex) {
            maximumSlotPermutationDifference = std::max(maximumSlotPermutationDifference,
                                                        std::abs(workspaceSix.cellBackArcWeakening[cellIndex] -
                                                                 reversedWorkspaceSix.cellBackArcWeakening[cellIndex]));
        }

        // Compare outer-belt cells against exact nearest Pass-1 seeded trench midpoint geodesic distance.
        std::vector<core::Vector3Double> seededMidpoints;
        double referenceSourceStrength = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCountSix; ++cellIndex) {
            if (levelSixBackArc->brittleDamage[cellIndex] > 0.0 &&
                levelSixBackArc->felsicThicknessMeters[cellIndex] > 0.0 &&
                workspaceSix.cellBackArcSourceStrength[cellIndex] > 0.0) {
                seededMidpoints.push_back(workspaceSix.cellBackArcTrenchMidpoint[cellIndex]);
                referenceSourceStrength =
                    std::max(referenceSourceStrength, workspaceSix.cellBackArcSourceStrength[cellIndex]);
            }
        }

        double maximumTieBreakWeakeningError = 0.0;
        double sumTieBreakWeakeningError = 0.0;
        double maximumGeodesicDistanceErrorMeters = 0.0;
        std::uint32_t checkedOuterBeltCells = 0U;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCountSix; ++cellIndex) {
            if (!(gridSix.cellDirections[cellIndex].coordinateX >= 0.0)) {
                continue;
            }
            double nearestDistanceMeters = gridSix.planetRadiusMeters * std::numbers::pi;
            for (const auto& midpoint : seededMidpoints) {
                const double cosine =
                    std::clamp(core::computeDotProduct(gridSix.cellDirections[cellIndex], midpoint), -1.0, 1.0);
                nearestDistanceMeters = std::min(nearestDistanceMeters, gridSix.planetRadiusMeters * std::acos(cosine));
            }
            if (nearestDistanceMeters > columnTectonics::backArcWeakeningInnerDistanceMeters &&
                nearestDistanceMeters < columnTectonics::backArcWeakeningOuterDistanceMeters) {
                const double expectedKernel =
                    1.0 - math::evaluateSmoothStep(columnTectonics::backArcWeakeningInnerDistanceMeters,
                                                   columnTectonics::backArcWeakeningOuterDistanceMeters,
                                                   nearestDistanceMeters);
                const double expectedWeakening = referenceSourceStrength * expectedKernel;
                const double error = std::abs(workspaceSix.cellBackArcWeakening[cellIndex] - expectedWeakening);
                maximumTieBreakWeakeningError = std::max(maximumTieBreakWeakeningError, error);
                sumTieBreakWeakeningError += error;
                maximumGeodesicDistanceErrorMeters =
                    std::max(maximumGeodesicDistanceErrorMeters,
                             std::abs(workspaceSix.cellBackArcDistanceMeters[cellIndex] - nearestDistanceMeters));
                ++checkedOuterBeltCells;
            }
        }
        const double meanTieBreakWeakeningError =
            checkedOuterBeltCells > 0U ? (sumTieBreakWeakeningError / static_cast<double>(checkedOuterBeltCells)) : 1.0;
        const double meanLevelSixSpacingMeters =
            std::sqrt((8.0 * std::numbers::pi) / (1.7320508075688772935 * static_cast<double>(cellCountSix))) *
            gridSix.planetRadiusMeters;
        if (currentTest.verbose) {
            std::printf("  [Task 2A L6 tie-break] outerBeltCells=%u slotPermDiff=%.3e maxDistErr=%.0f m (%.2f dx) "
                        "meanWeakErr=%.3e maxWeakErr=%.3e\n",
                        checkedOuterBeltCells, maximumSlotPermutationDifference, maximumGeodesicDistanceErrorMeters,
                        maximumGeodesicDistanceErrorMeters / meanLevelSixSpacingMeters, meanTieBreakWeakeningError,
                        maximumTieBreakWeakeningError);
        }
        requireSimulationCondition(
            failures,
            hasActiveTrenchSix && hasReversedActiveTrenchSix && checkedOuterBeltCells > 50U &&
                maximumSlotPermutationDifference == 0.0 &&
                maximumGeodesicDistanceErrorMeters < 0.25 * meanLevelSixSpacingMeters &&
                meanTieBreakWeakeningError < 0.01,
            "L6 back-arc geodesic tie-breaking is bitwise invariant under neighbor slot permutation and tracks "
            "nearest trench midpoint within < 0.25 dx across ring-2/3");
    }

    // 2B. Katz (2003) hydrous sub-arc melting depends monotonically on slab water: dry planet yields exact 0.0 arc melt
    //     at 1600 K while wet ocean yields positive arc felsic with < 1e-13 conservation.
    planetColumns::PlanetParameters hydrousParameters{};
    hydrousParameters.subdivisionLevel = 3U;
    hydrousParameters.seed = 0U;
    hydrousParameters.mixingAmplitude = 0.0;
    hydrousParameters.enableAtmosphere = true;
    auto runHydrousArcCase = [&](double oceanWaterDepthMeters) -> std::pair<double, double> {
        auto columns = planetEvolution::initializePlanetColumns(hydrousParameters);
        const auto& grid = *columns->grid;
        const std::uint32_t cellCount = columns->columnCount();
        columns->atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
        columns->atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
        columns->atmosphere.mantleWaterMassKilograms = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const bool isTrench = (cellIndex == 0U);
            configureThermalColumnState(*columns, cellIndex, 288.0, 1600.0, 520.0, isTrench ? 90'000.0 : 75'000.0,
                                        isTrench ? 15'000.0 : 7'000.0, isTrench ? 0.0 : 12'000.0, 0.0);
            columns->brittleDamage[cellIndex] = isTrench ? 0.85 : 0.0;
            columns->waterMassKilograms[cellIndex] = oceanWaterDepthMeters *
                                                     planetColumns::referenceWaterDensityKilogramsPerCubicMeter *
                                                     grid.cellAreasSquareMeters[cellIndex];
        }
        const auto balanceBefore = planetColumns::computePlanetColumnBalance(*columns);
        columnTectonics::CrustalDifferentiationWorkspace workspace{};
        columnTectonics::ColumnTectonicsStepSummary summary{};
        columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.0, 0.5, workspace, summary, nullptr, nullptr,
                                                            0.0, 0.0);
        const auto balanceAfter = planetColumns::computePlanetColumnBalance(*columns);
        const double energyDrift = std::abs(balanceAfter.totalEnergyJoules - balanceBefore.totalEnergyJoules) /
                                   std::max(std::abs(balanceBefore.totalEnergyJoules), 1.0);
        return {summary.arcFelsicProducedKilograms, energyDrift};
    };
    const auto [dryArcMass, dryEnergyDrift] = runHydrousArcCase(0.0);
    const auto [shallowWetArcMass, shallowWetEnergyDrift] = runHydrousArcCase(400.0);
    const auto [deepOceanArcMass, deepOceanEnergyDrift] = runHydrousArcCase(4'000.0);
    if (currentTest.verbose) {
        std::printf("  [Task 2B Katz hydrous arc] dry=%.3e kg shallow=%.3e kg deep=%.3e kg energyDrift=%.2e\n",
                    dryArcMass, shallowWetArcMass, deepOceanArcMass, deepOceanEnergyDrift);
    }
    requireSimulationCondition(
        failures,
        dryArcMass == 0.0 && shallowWetArcMass > 0.0 && deepOceanArcMass > shallowWetArcMass &&
            dryEnergyDrift < 1.0e-13 && shallowWetEnergyDrift < 1.0e-13 && deepOceanEnergyDrift < 1.0e-13,
        "Katz (2003) hydrous arc melting yields exact 0.0 on dry 1600 K planet and increases monotonically with slab "
        "water with < 1e-13 energy conservation");

    // 2C. Syracuse & Abers (2006) geodesic trench-to-arc distance on L6 (~112 km cell spacing): arc magma suppresses
    //     cold ring-1 forearc (~56 km) and peaks on ring-2 (~168 km).
    planetColumns::PlanetParameters levelSixParameters{};
    levelSixParameters.subdivisionLevel = 6U;
    levelSixParameters.seed = 0U;
    levelSixParameters.mixingAmplitude = 0.0;
    auto levelSixColumns = planetEvolution::initializePlanetColumns(levelSixParameters);
    requireSimulationCondition(failures, levelSixColumns.has_value(), "Task 2C L6 geodesic arc fixture initializes");
    if (!levelSixColumns) {
        return;
    }
    const auto& gridSix = *levelSixColumns->grid;
    const std::uint32_t cellCountSix = levelSixColumns->columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCountSix; ++cellIndex) {
        const bool isOcean = gridSix.cellDirections[cellIndex].coordinateX < 0.0;
        configureThermalColumnState(*levelSixColumns, cellIndex, 285.0, 1620.0, 520.0, isOcean ? 90'000.0 : 120'000.0,
                                    7'000.0, isOcean ? 0.0 : 10'000.0, 0.0);
    }
    std::uint32_t trenchCell = cellCountSix;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCountSix; ++cellIndex) {
        if (!(gridSix.cellDirections[cellIndex].coordinateX < 0.0)) {
            continue;
        }
        const std::uint8_t neighborCount = gridSix.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const auto& edge = gridSix.edges[gridSix.cellIncidentEdgeIndices[cellIndex][slot]];
            const std::uint32_t neighbor =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            if (gridSix.cellDirections[neighbor].coordinateX >= 0.0) {
                trenchCell = cellIndex;
                break;
            }
        }
        if (trenchCell < cellCountSix) {
            break;
        }
    }
    requireSimulationCondition(failures, trenchCell < cellCountSix, "Located L6 ocean-continent trench cell");
    if (trenchCell < cellCountSix) {
        const std::vector<double> felsicBefore = levelSixColumns->felsicMassKilograms;
        std::vector<double> edgeSubductedBasalt(cellCountSix, 0.0);
        edgeSubductedBasalt[trenchCell] = 1.0e18;
        columnTectonics::CrustalDifferentiationWorkspace workspace{};
        columnTectonics::ColumnTectonicsStepSummary summary{};
        columnTectonics::differentiateCrustalColumnsSubstep(*levelSixColumns, 0.0, 0.5, workspace, summary, nullptr,
                                                            nullptr, 0.0, 0.0, nullptr, edgeSubductedBasalt);
        double coldForearcRingGain = 0.0;
        double physicalArcBandGain = 0.0;
        const auto& trenchDirection = gridSix.cellDirections[trenchCell];
        const double radiusMeters = gridSix.planetRadiusMeters;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCountSix; ++cellIndex) {
            const double gain =
                std::max(0.0, levelSixColumns->felsicMassKilograms[cellIndex] - felsicBefore[cellIndex]);
            if (!(gain > 0.0)) {
                continue;
            }
            const double distanceFromTrenchCenterMeters =
                radiusMeters *
                std::acos(
                    std::clamp(core::computeDotProduct(gridSix.cellDirections[cellIndex], trenchDirection), -1.0, 1.0));
            if (distanceFromTrenchCenterMeters < 140'000.0) {
                coldForearcRingGain += gain;
            } else if (distanceFromTrenchCenterMeters >= 140'000.0 && distanceFromTrenchCenterMeters <= 360'000.0) {
                physicalArcBandGain += gain;
            }
        }
        if (currentTest.verbose) {
            std::printf("  [Task 2C Syracuse & Abers L6] forearcRing1=%.3e kg physicalArcBand=%.3e kg\n",
                        coldForearcRingGain, physicalArcBandGain);
        }
        requireSimulationCondition(
            failures, coldForearcRingGain == 0.0 && physicalArcBandGain > 0.0,
            "Syracuse & Abers (2006) L6 geodesic arc skips cold ~56 km forearc and emplaces magma in physical "
            "100-250 km volcanic arc belt");
    }
}

void checkGravityScaledEclogiteRootDelamination(int& failures) {
    auto runDelaminationGravityCase = [](double surfaceGravity, double felsicMeters, double basaltMeters) {
        planetColumns::PlanetParameters parameters{};
        parameters.subdivisionLevel = 3U;
        parameters.seed = 0U;
        parameters.mixingAmplitude = 0.0;
        parameters.enableAtmosphere = false;
        auto columns = planetEvolution::initializePlanetColumns(parameters);
        columns->elapsedSeconds = chronology::planetGenerationEnd.epochSeconds;
        columns->parameters.surfaceGravityMetersPerSecondSquared = surfaceGravity;
        const std::uint32_t cellCount = columns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            configureThermalColumnState(*columns, cellIndex, 275.0, 1600.0, 620.0, 80'000.0, 7'000.0, 0.0, 0.0);
        }
        configureThermalColumnState(*columns, 0U, 275.0, 1600.0, 620.0, 155'000.0, basaltMeters, felsicMeters,
                                    75'000.0);
        columns->soilRegolithMassKilograms[0U] = 5.0e14;
        columns->vegetationCarbonMassKilograms[0U] = 2.0e13;
        columns->crustCarbonateCarbonDioxideMassKilograms[0U] = 1.0e15;
        columns->atmosphere.crustCarbonateCarbonDioxideMassKilograms = 1.0e15;
        planetColumns::seedColumnStratigraphyFromBulkScalars(*columns, 0U);
        planetColumns::computeColumnIsostasy(*columns);

        const auto balanceBefore = planetColumns::computePlanetColumnBalance(*columns);
        const double elevationBefore = columns->elevationMeters[0U];
        const double felsicBefore = columns->felsicMassKilograms[0U];
        const double basaltBefore = columns->basaltMassKilograms[0U];
        const double lithosphereBefore = columns->lithosphereThicknessMeters[0U];
        const double soilBefore = columns->soilRegolithMassKilograms[0U];
        const double vegetationBefore = columns->vegetationCarbonMassKilograms[0U];
        const double carbonateBefore = columns->crustCarbonateCarbonDioxideMassKilograms[0U];

        columnTectonics::CrustalDifferentiationWorkspace workspace{};
        columnTectonics::ColumnTectonicsStepSummary summary{};
        const double rateFactor = 1.0 - std::exp(-(4.0e6 * chronology::secondsPerJulianYear) /
                                                 columnTectonics::subductionRecyclingTimescaleSeconds);
        columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.0, rateFactor, workspace, summary, nullptr,
                                                            nullptr, 0.0, 0.0);
        planetColumns::computeColumnIsostasy(*columns);
        const auto balanceAfter = planetColumns::computePlanetColumnBalance(*columns);
        const auto stepVerified = planetColumns::verifyPlanetColumnStepFromBalance(balanceBefore, *columns);
        if (!stepVerified && currentTest.verbose) {
            std::printf("  [Task 3 verify error g=%.2f felsic=%.0f] %s\n", surfaceGravity, felsicMeters,
                        stepVerified.error().c_str());
        }
        const double gravitationalPotentialDeltaJoules = planetColumns::computeCompensatedScalarDelta(
            balanceBefore.lithosphericGravitationalPotentialEnergyJoules,
            balanceBefore.lithosphericGravitationalPotentialEnergyCompensationJoules,
            balanceAfter.lithosphericGravitationalPotentialEnergyJoules,
            balanceAfter.lithosphericGravitationalPotentialEnergyCompensationJoules);
        const double buoyancyMechanicalWorkJoules = planetColumns::computeCompensatedScalarDelta(
            balanceBefore.cumulativeBuoyancyMechanicalWorkJoules,
            balanceBefore.cumulativeBuoyancyMechanicalWorkCompensationJoules,
            balanceAfter.cumulativeBuoyancyMechanicalWorkJoules,
            balanceAfter.cumulativeBuoyancyMechanicalWorkCompensationJoules);
        const double viscousMechanicalDissipationJoules = planetColumns::computeCompensatedScalarDelta(
            balanceBefore.cumulativeViscousMechanicalDissipationJoules,
            balanceBefore.cumulativeViscousMechanicalDissipationCompensationJoules,
            balanceAfter.cumulativeViscousMechanicalDissipationJoules,
            balanceAfter.cumulativeViscousMechanicalDissipationCompensationJoules);

        struct DelaminationOutcome {
            double elevationDeltaMeters = 0.0;
            double lithosphereLossMeters = 0.0;
            double basaltLossKilograms = 0.0;
            double felsicLossKilograms = 0.0;
            double surfaceCoverLossKilograms = 0.0;
            double relativeMassDrift = 0.0;
            double relativeEnergyDrift = 0.0;
            double gravitationalPotentialDeltaJoules = 0.0;
            double buoyancyMechanicalWorkJoules = 0.0;
            double viscousMechanicalDissipationJoules = 0.0;
            bool stepConservationVerified = false;
        };
        return DelaminationOutcome{
            .elevationDeltaMeters = columns->elevationMeters[0U] - elevationBefore,
            .lithosphereLossMeters = lithosphereBefore - columns->lithosphereThicknessMeters[0U],
            .basaltLossKilograms = basaltBefore - columns->basaltMassKilograms[0U],
            .felsicLossKilograms = std::abs(columns->felsicMassKilograms[0U] - felsicBefore),
            .surfaceCoverLossKilograms =
                std::abs(columns->soilRegolithMassKilograms[0U] - soilBefore) +
                std::abs(columns->vegetationCarbonMassKilograms[0U] - vegetationBefore) +
                std::abs(columns->crustCarbonateCarbonDioxideMassKilograms[0U] - carbonateBefore),
            .relativeMassDrift = std::abs(balanceAfter.totalMassKilograms - balanceBefore.totalMassKilograms) /
                                 std::max(balanceBefore.totalMassKilograms, 1.0),
            .relativeEnergyDrift = std::abs(balanceAfter.totalEnergyJoules - balanceBefore.totalEnergyJoules) /
                                   std::max(std::abs(balanceBefore.totalEnergyJoules), 1.0),
            .gravitationalPotentialDeltaJoules = gravitationalPotentialDeltaJoules,
            .buoyancyMechanicalWorkJoules = buoyancyMechanicalWorkJoules,
            .viscousMechanicalDissipationJoules = viscousMechanicalDissipationJoules,
            .stepConservationVerified = stepVerified.has_value(),
        };
    };

    const auto marsOutcome = runDelaminationGravityCase(3.72, 62'000.0, 8'500.0);
    const auto earthOutcome = runDelaminationGravityCase(9.81, 62'000.0, 8'500.0);
    const auto earthShallowOutcome = runDelaminationGravityCase(9.81, 35'000.0, 8'000.0);
    const auto superEarthShallowOutcome = runDelaminationGravityCase(19.62, 35'000.0, 8'000.0);
    if (currentTest.verbose) {
        std::printf("  [Task 3 delamination] Mars(62km) dHL=%.1f m | Earth(62km) dElev=%+.1f m dHL=%.1f m "
                    "dGPE=%+.3e J W_buoy=%.3e J Phi=%.3e J verified=%d coverLoss=%.1e | Earth(35km) dHL=%.1f m | "
                    "2g(35km) dElev=%+.1f m dHL=%.1f m dGPE=%+.3e J\n",
                    marsOutcome.lithosphereLossMeters, earthOutcome.elevationDeltaMeters,
                    earthOutcome.lithosphereLossMeters, earthOutcome.gravitationalPotentialDeltaJoules,
                    earthOutcome.buoyancyMechanicalWorkJoules, earthOutcome.viscousMechanicalDissipationJoules,
                    earthOutcome.stepConservationVerified ? 1 : 0, earthOutcome.surfaceCoverLossKilograms,
                    earthShallowOutcome.lithosphereLossMeters, superEarthShallowOutcome.elevationDeltaMeters,
                    superEarthShallowOutcome.lithosphereLossMeters,
                    superEarthShallowOutcome.gravitationalPotentialDeltaJoules);
    }
    requireSimulationCondition(
        failures,
        marsOutcome.lithosphereLossMeters == 0.0 && marsOutcome.basaltLossKilograms == 0.0 &&
            earthOutcome.lithosphereLossMeters > 20'000.0 && earthOutcome.basaltLossKilograms > 0.0 &&
            earthOutcome.elevationDeltaMeters > 200.0 && earthOutcome.felsicLossKilograms == 0.0 &&
            earthOutcome.surfaceCoverLossKilograms == 0.0 && earthOutcome.relativeMassDrift < 1.0e-13 &&
            earthOutcome.relativeEnergyDrift < 1.0e-13 && earthOutcome.stepConservationVerified &&
            std::abs(earthOutcome.gravitationalPotentialDeltaJoules) > 1.0e22 &&
            (earthOutcome.buoyancyMechanicalWorkJoules + earthOutcome.viscousMechanicalDissipationJoules) > 1.0e22 &&
            earthShallowOutcome.lithosphereLossMeters == 0.0 &&
            superEarthShallowOutcome.lithosphereLossMeters > 20'000.0 &&
            superEarthShallowOutcome.elevationDeltaMeters > 200.0 &&
            superEarthShallowOutcome.surfaceCoverLossKilograms == 0.0 &&
            superEarthShallowOutcome.stepConservationVerified &&
            std::abs(superEarthShallowOutcome.gravitationalPotentialDeltaJoules) > 1.0e22 &&
            (superEarthShallowOutcome.buoyancyMechanicalWorkJoules +
             superEarthShallowOutcome.viscousMechanicalDissipationJoules) > 1.0e22,
        "Gravity-scaled eclogitic root delamination causes strict net uplift, closes lithospheric GPE & mechanical "
        "work/dissipation through VerifyPlanetColumnStep, scales inversely with g (Mars vs Earth vs 2g), preserves "
        "buoyant felsic crust and surface soil/vegetation/carbonate identically, and conserves mass/energy");
}

void checkLowerCrustSpreadingDecouplingAndCfl(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 4U;
    parameters.seed = 0U;
    parameters.mixingAmplitude = 0.0;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Task 4 SpreadLowerCrust fixture initializes");
    if (!columns) {
        return;
    }

    const auto& grid = *columns->grid;
    const std::uint32_t cellCount = columns->columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool isOrogen = grid.cellDirections[cellIndex].coordinateX > 0.65;
        // 47 km felsic + 7 km basalt (P_Moho = 1.447 GPa < 1.50 GPa) over 75 km hot lithosphere isolates pure Bird
        // (1991) lower-crustal Poiseuille flow cleanly below eclogite delamination onset while vigorously exceeding
        // brittle support.
        configureThermalColumnState(*columns, cellIndex, 285.0, 1720.0, 620.0, 75'000.0, 7'000.0,
                                    isOrogen ? 47'000.0 : 25'000.0, isOrogen ? 20'000.0 : 15'000.0);
        columns->coarseSiliciclasticMassKilograms[cellIndex] = isOrogen ? 4.0e15 : 1.0e15;
        columns->fineSiliciclasticMassKilograms[cellIndex] = isOrogen ? 2.0e15 : 5.0e14;
        columns->soilRegolithMassKilograms[cellIndex] = isOrogen ? 8.0e14 : 2.0e14;
        columns->vegetationCarbonMassKilograms[cellIndex] = isOrogen ? 3.0e13 : 1.0e13;
        columns->crustCarbonateCarbonDioxideMassKilograms[cellIndex] = isOrogen ? 9.0e14 : 3.0e14;
        columns->biogenicCarbonateCarbonDioxideMassKilograms[cellIndex] = isOrogen ? 4.0e14 : 1.0e14;
        columns->evaporiteThicknessMeters[cellIndex] = isOrogen ? 90.0 : 25.0;
        columns->maficVolcanicEdificeThicknessMeters[cellIndex] = isOrogen ? 600.0 : 100.0;
        columns->felsicVolcanicEdificeThicknessMeters[cellIndex] = isOrogen ? 900.0 : 150.0;
        columns->glacialErosionDepthMeters[cellIndex] = isOrogen ? 400.0 : 50.0;
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(*columns);
    planetColumns::computeColumnIsostasy(*columns);

    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const double diffusionRatePerSecond =
        columnTectonics::computeMaximumLowerCrustDiffusionRatePerSecond(*columns, *compactGeometry);
    const std::vector<double> felsicBefore = columns->felsicMassKilograms;
    const std::vector<double> keelBefore = columns->cratonicKeelThicknessMeters;
    const std::vector<double> coarseBefore = columns->coarseSiliciclasticMassKilograms;
    const std::vector<double> fineBefore = columns->fineSiliciclasticMassKilograms;
    const std::vector<double> soilBefore = columns->soilRegolithMassKilograms;
    const std::vector<double> vegetationBefore = columns->vegetationCarbonMassKilograms;
    const std::vector<double> carbonateBefore = columns->crustCarbonateCarbonDioxideMassKilograms;
    const std::vector<double> biogenicBefore = columns->biogenicCarbonateCarbonDioxideMassKilograms;
    const std::vector<double> evaporiteBefore = columns->evaporiteThicknessMeters;
    const std::vector<double> maficEdificeBefore = columns->maficVolcanicEdificeThicknessMeters;
    const std::vector<double> felsicEdificeBefore = columns->felsicVolcanicEdificeThicknessMeters;
    const std::vector<double> glacialBefore = columns->glacialErosionDepthMeters;

    const auto balanceBefore = planetColumns::computePlanetColumnBalance(*columns);
    std::vector<double> zeroEdgeVelocity(columns->edgeCount(), 0.0);
    columnTectonics::ColumnTectonicsStepSummary summary{};
    const double durationSeconds = 5.0e6 * chronology::secondsPerJulianYear;
    const std::uint32_t diffusionSubsteps = static_cast<std::uint32_t>(std::clamp(
        std::ceil((diffusionRatePerSecond * durationSeconds) / columnTectonics::lowerCrustDiffusionCflNumber), 1.0,
        static_cast<double>(columnTectonics::maximumLowerCrustDiffusionSubsteps)));
    columnTectonics::advectAndDifferentiateCrustalColumns(*columns, zeroEdgeVelocity, durationSeconds,
                                                          diffusionSubsteps, summary, nullptr);
    const auto balanceAfter = planetColumns::computePlanetColumnBalance(*columns);

    double maximumFelsicTransferKilograms = 0.0;
    double maximumCoverOrKeelDrift = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumFelsicTransferKilograms =
            std::max(maximumFelsicTransferKilograms,
                     std::abs(columns->felsicMassKilograms[cellIndex] - felsicBefore[cellIndex]));
        maximumCoverOrKeelDrift = std::max({
            maximumCoverOrKeelDrift,
            std::abs(columns->cratonicKeelThicknessMeters[cellIndex] - keelBefore[cellIndex]),
            std::abs(columns->coarseSiliciclasticMassKilograms[cellIndex] - coarseBefore[cellIndex]),
            std::abs(columns->fineSiliciclasticMassKilograms[cellIndex] - fineBefore[cellIndex]),
            std::abs(columns->soilRegolithMassKilograms[cellIndex] - soilBefore[cellIndex]),
            std::abs(columns->vegetationCarbonMassKilograms[cellIndex] - vegetationBefore[cellIndex]),
            std::abs(columns->crustCarbonateCarbonDioxideMassKilograms[cellIndex] - carbonateBefore[cellIndex]),
            std::abs(columns->biogenicCarbonateCarbonDioxideMassKilograms[cellIndex] - biogenicBefore[cellIndex]),
            std::abs(columns->evaporiteThicknessMeters[cellIndex] - evaporiteBefore[cellIndex]),
            std::abs(columns->maficVolcanicEdificeThicknessMeters[cellIndex] - maficEdificeBefore[cellIndex]),
            std::abs(columns->felsicVolcanicEdificeThicknessMeters[cellIndex] - felsicEdificeBefore[cellIndex]),
            std::abs(columns->glacialErosionDepthMeters[cellIndex] - glacialBefore[cellIndex]),
        });
    }
    const double relativeMassDrift = std::abs(balanceAfter.totalMassKilograms - balanceBefore.totalMassKilograms) /
                                     std::max(balanceBefore.totalMassKilograms, 1.0);
    const double relativeEnergyDrift = std::abs(balanceAfter.totalEnergyJoules - balanceBefore.totalEnergyJoules) /
                                       std::max(std::abs(balanceBefore.totalEnergyJoules), 1.0);
    if (currentTest.verbose) {
        std::printf(
            "  [Task 4 SpreadLowerCrust] diffRate=%.3e /s substeps=%u maxFelsicMove=%.3e kg coverKeelDrift=%.2e\n",
            diffusionRatePerSecond, diffusionSubsteps, maximumFelsicTransferKilograms, maximumCoverOrKeelDrift);
    }
    requireSimulationCondition(
        failures,
        diffusionRatePerSecond > 0.0 && maximumFelsicTransferKilograms > 1.0e16 && maximumCoverOrKeelDrift == 0.0 &&
            relativeMassDrift < 1.0e-13 && relativeEnergyDrift < 1.0e-13,
        "Bird (1991) lower-crustal Poiseuille flow moves deep felsic crust stably under diffusion CFL while leaving "
        "surface sediments, soil, vegetation, carbonate, evaporite, edifices, glacial depth, and sub-Moho keel "
        "strictly untouched (0.0 transfer)");
}

void checkIntensiveRelaxedCrustalMassAdvection(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 3U;
    parameters.seed = 0U;
    parameters.mixingAmplitude = 0.0;
    auto runVelocityPattern = [&](double signedRadialSpeedMetersPerSecond) -> double {
        auto columns = planetEvolution::initializePlanetColumns(parameters);
        const auto& grid = *columns->grid;
        const std::uint32_t cellCount = columns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            configureThermalColumnState(*columns, cellIndex, 280.0, 1600.0, 520.0, 100'000.0, 7'000.0, 30'000.0, 0.0);
        }
        std::vector<double> edgeNormalVelocity(columns->edgeCount(), 0.0);
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[0U];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[0U][slot];
            const double outwardSign = static_cast<double>(grid.cellIncidentEdgeSigns[0U][slot]);
            edgeNormalVelocity[edgeIndex] = outwardSign * signedRadialSpeedMetersPerSecond;
        }
        columnTectonics::ColumnTectonicsStepSummary summary{};
        columnTectonics::advectAndDifferentiateCrustalColumns(
            *columns, edgeNormalVelocity, 2.0e6 * chronology::secondsPerJulianYear, 4U, summary, nullptr);
        const double areaZero = std::max(grid.cellAreasSquareMeters[0U], 1.0);
        const double crustMassPerArea = (columns->basaltMassKilograms[0U] + columns->felsicMassKilograms[0U] +
                                         columns->surfaceIronMassKilograms[0U]) /
                                        areaZero;
        return crustMassPerArea - columns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[0U];
    };

    const double convergentUnrelaxedLoad = runVelocityPattern(-0.04 / chronology::secondsPerJulianYear);
    const double divergentUnrelaxedLoad = runVelocityPattern(+0.04 / chronology::secondsPerJulianYear);
    if (currentTest.verbose) {
        std::printf("  [Task 5 intensive relaxedMass] convergent q_unrel=%+.3e kg/m^2 divergent q_unrel=%+.3e kg/m^2\n",
                    convergentUnrelaxedLoad, divergentUnrelaxedLoad);
    }
    requireSimulationCondition(
        failures, convergentUnrelaxedLoad > 1.0e6 && divergentUnrelaxedLoad < -1.0e6,
        "Intensive material-derivative advection of relaxedCrustalMassPerArea produces positive foreland load "
        "(q_unrel > 0) under pure convergence and negative Weissel-Karner rift unloading (q_unrel < 0) under pure "
        "divergence");
}

void checkMantleMeltingLatentHeatMorbRiftRetentionAndOxicFlora(int& failures) {
    // 6A + 6B: Katz (2003) melting latent heat cools residual mantle with < 1e-13 energy closure; extensional gate
    // blocks MORB on static/converging cells; modern 1600 K yields ~6-7 km MORB while hot 1800 K Archean yields > 15
    // km.
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 3U;
    parameters.seed = 0U;
    parameters.mixingAmplitude = 0.0;
    auto runRidgeCase = [&](double mantleTemperatureKelvin, double divergenceGate) {
        auto columns = planetEvolution::initializePlanetColumns(parameters);
        const std::uint32_t cellCount = columns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            configureThermalColumnState(*columns, cellIndex, 280.0, mantleTemperatureKelvin, 520.0, 20'000.0, 2'000.0,
                                        0.0, 0.0);
        }
        const auto balanceBefore = planetColumns::computePlanetColumnBalance(*columns);
        const double mantleTemperatureBefore = columns->mantleTemperatureKelvin[0U];
        std::vector<double> extensionalGate(cellCount, divergenceGate);
        columnTectonics::CrustalDifferentiationWorkspace workspace{};
        columnTectonics::ColumnTectonicsStepSummary summary{};
        // Single closed-system step measures exact adiabatic energy conservation & residual mantle cooling; then
        // check physical MORB equilibrium thickness from computeAdiabaticDecompressionMeltMeters directly.
        columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.75, 0.0, workspace, summary, nullptr, nullptr,
                                                            0.0, 0.0, nullptr, {}, extensionalGate);
        const auto balanceAfter = planetColumns::computePlanetColumnBalance(*columns);
        const double relativeEnergyDrift = std::abs(balanceAfter.totalEnergyJoules - balanceBefore.totalEnergyJoules) /
                                           std::max(std::abs(balanceBefore.totalEnergyJoules), 1.0);
        const double equilibriumTargetMeters =
            std::min(columnTectonics::maximumRidgeDecompressionBasaltThicknessMeters,
                     columnTectonics::computeAdiabaticDecompressionMeltMeters(
                         mantleTemperatureKelvin, columnTectonics::youngRidgeLithosphereThicknessMeters, 0.0, 0.0,
                         columns->parameters.surfaceGravityMetersPerSecondSquared));
        struct RidgeOutcome {
            double emplacedMassKilograms = 0.0;
            double finalBasaltMeters = 0.0;
            double equilibriumTargetMeters = 0.0;
            double mantleTemperatureDeltaKelvin = 0.0;
            double finalCrustTemperatureKelvin = 0.0;
            double finalMantleTemperatureKelvin = 0.0;
            double relativeEnergyDrift = 0.0;
        };
        return RidgeOutcome{
            .emplacedMassKilograms = summary.ridgeBasaltEmplacedKilograms,
            .finalBasaltMeters = columns->basaltThicknessMeters[0U],
            .equilibriumTargetMeters = equilibriumTargetMeters,
            .mantleTemperatureDeltaKelvin = columns->mantleTemperatureKelvin[0U] - mantleTemperatureBefore,
            .finalCrustTemperatureKelvin = columns->crustTemperatureKelvin[0U],
            .finalMantleTemperatureKelvin = columns->mantleTemperatureKelvin[0U],
            .relativeEnergyDrift = relativeEnergyDrift,
        };
    };

    const auto staticRidge = runRidgeCase(1650.0, 0.0);
    const auto modernRidge = runRidgeCase(1600.0, 1.0);
    const auto archeanRidge = runRidgeCase(1800.0, 1.0);
    if (currentTest.verbose) {
        std::printf("  [Task 6A/6B MORB+latent] static=%.1e kg | modern(1600K) target=%.1f m H=%.1f m dTm=%+.4f K | "
                    "archean(1800K) target=%.1f m H=%.1f m dTm=%+.4f K energyDrift=%.2e\n",
                    staticRidge.emplacedMassKilograms, modernRidge.equilibriumTargetMeters,
                    modernRidge.finalBasaltMeters, modernRidge.mantleTemperatureDeltaKelvin,
                    archeanRidge.equilibriumTargetMeters, archeanRidge.finalBasaltMeters,
                    archeanRidge.mantleTemperatureDeltaKelvin, archeanRidge.relativeEnergyDrift);
    }
    requireSimulationCondition(
        failures,
        staticRidge.emplacedMassKilograms == 0.0 && modernRidge.equilibriumTargetMeters > 6'000.0 &&
            modernRidge.equilibriumTargetMeters < 7'500.0 && archeanRidge.equilibriumTargetMeters > 15'000.0 &&
            archeanRidge.equilibriumTargetMeters <= 25'000.0 && archeanRidge.finalBasaltMeters > 12'000.0 &&
            modernRidge.mantleTemperatureDeltaKelvin < 0.0 && archeanRidge.mantleTemperatureDeltaKelvin < 0.0 &&
            modernRidge.finalCrustTemperatureKelvin <= modernRidge.finalMantleTemperatureKelvin + 1.0e-6 &&
            modernRidge.relativeEnergyDrift < 1.0e-13 && archeanRidge.relativeEnergyDrift < 1.0e-13,
        "MORB ridge emplacement obeys extensional gate, produces ~6-7 km modern vs 15-25 km Archean target (>12 km "
        "emplaced), cools residual mantle via Katz (2003) latent heat, and conserves energy < 1e-13");

    // 6C: riftRetention consistently blocks felsic and cratonic keel transport across an actively opening rift.
    auto riftColumns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, riftColumns.has_value(), "Task 6C riftRetention fixture initializes");
    if (riftColumns) {
        const auto& grid = *riftColumns->grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < riftColumns->columnCount(); ++cellIndex) {
            configureThermalColumnState(*riftColumns, cellIndex, 280.0, 1600.0, 520.0, 120'000.0, 7'000.0, 0.0, 0.0);
        }
        const auto& edgeZero = grid.edges[0U];
        const std::uint32_t donorCell = edgeZero.firstCellIndex;
        const std::uint32_t receiverCell = edgeZero.secondCellIndex;
        configureThermalColumnState(*riftColumns, donorCell, 280.0, 1600.0, 520.0, 140'000.0, 7'000.0, 30'000.0,
                                    90'000.0);
        const double receiverRelaxedBefore =
            riftColumns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[receiverCell];
        std::vector<double> velocity(riftColumns->edgeCount(), 0.0);
        std::vector<double> riftOpening(riftColumns->edgeCount(), 0.0);
        velocity[0U] = 0.05 / chronology::secondsPerJulianYear;
        riftOpening[0U] = 1.0;
        columnTectonics::ColumnTectonicsStepSummary summary{};
        columnTectonics::advectAndDifferentiateCrustalColumns(
            *riftColumns, velocity, 2.0e6 * chronology::secondsPerJulianYear, 2U, summary, nullptr, riftOpening);
        requireSimulationCondition(
            failures,
            riftColumns->felsicMassKilograms[receiverCell] == 0.0 &&
                riftColumns->cratonicKeelThicknessMeters[receiverCell] == 0.0 &&
                riftColumns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[receiverCell] <=
                    receiverRelaxedBefore + 1.0e-9,
            "riftRetention == 0 across actively opening rift blocks felsic, cratonic keel, and continental relaxed "
            "crustal memory flux identically");
    }

    // 6D: Volcanic resurfacing oxidizes destroyed flora to CO2 under oxic pO2 and buries under anoxic pO2 == 0.
    auto runFloraResurfacingCase = [](double oxygenMassKilograms) {
        planetColumns::PlanetParameters atmosphereParameters{};
        atmosphereParameters.subdivisionLevel = 3U;
        atmosphereParameters.seed = 0U;
        atmosphereParameters.mixingAmplitude = 0.0;
        atmosphereParameters.enableAtmosphere = true;
        auto columns = planetEvolution::initializePlanetColumns(atmosphereParameters);
        for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
            configureThermalColumnState(*columns, cellIndex, 288.0, 1600.0, 520.0, 20'000.0, 1'000.0, 0.0, 0.0);
        }
        columns->vegetationCarbonMassKilograms[0U] = 1.0e14;
        columns->atmosphere.atmosphericOxygenMassKilograms = oxygenMassKilograms;
        columns->atmosphere.atmosphericNitrogenMassKilograms = 3.9e18;
        columns->atmosphere.atmosphericCarbonDioxideMassKilograms = 3.0e15;
        columns->atmosphere.buriedOrganicCarbonMassKilograms = 0.0;
        const double surfaceArea = 4.0 * std::numbers::pi * columns->parameters.referenceRadiusMeters *
                                   columns->parameters.referenceRadiusMeters;
        columnAtmosphere::refreshHydrostaticAtmosphereState(
            columns->atmosphere, columns->parameters.surfaceGravityMetersPerSecondSquared, surfaceArea, 288.0);
        const double carbonDioxideBefore = columns->atmosphere.atmosphericCarbonDioxideMassKilograms;
        const double oxygenBefore = columns->atmosphere.atmosphericOxygenMassKilograms;
        const double buriedBefore = columns->atmosphere.buriedOrganicCarbonMassKilograms;
        std::vector<double> fullDivergenceGate(columns->columnCount(), 1.0);
        columnTectonics::CrustalDifferentiationWorkspace workspace{};
        columnTectonics::ColumnTectonicsStepSummary summary{};
        columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.8, 0.0, workspace, summary, nullptr, nullptr,
                                                            0.0, 0.0, nullptr, {}, fullDivergenceGate);
        const auto validState = planetColumns::validatePlanetColumnsState(*columns);
        struct FloraOutcome {
            double carbonDioxideGain = 0.0;
            double oxygenLoss = 0.0;
            double buriedGain = 0.0;
            bool stateValid = false;
        };
        return FloraOutcome{
            .carbonDioxideGain = columns->atmosphere.atmosphericCarbonDioxideMassKilograms - carbonDioxideBefore,
            .oxygenLoss = oxygenBefore - columns->atmosphere.atmosphericOxygenMassKilograms,
            .buriedGain = columns->atmosphere.buriedOrganicCarbonMassKilograms - buriedBefore,
            .stateValid = validState.has_value(),
        };
    };
    const auto oxicFlora = runFloraResurfacingCase(1.1e18);
    const auto anoxicFlora = runFloraResurfacingCase(0.0);
    requireSimulationCondition(
        failures,
        oxicFlora.stateValid && oxicFlora.carbonDioxideGain > 0.0 && oxicFlora.oxygenLoss > 0.0 &&
            oxicFlora.buriedGain == 0.0 && anoxicFlora.stateValid && anoxicFlora.carbonDioxideGain == 0.0 &&
            anoxicFlora.buriedGain > 0.0,
        "Lava resurfacing oxidizes destroyed flora to CO2 under oxic atmosphere (refreshing hydrostatic state) and "
        "buries organic carbon only when anoxic");

    // 6E: Shared rheology::computePressureTemperatureCreepViscosityPascalSeconds parity in mantle and lower crust.
    const double mantleHelperViscosity = columnMantle::computeUpperMantleViscosityPascalSeconds(1750.0);
    const double mantleSharedViscosity =
        std::clamp(rheology::computePressureTemperatureCreepViscosityPascalSeconds(
                       columnMantle::upperMantleToBulkReferenceViscosityRatio *
                           thermodynamics::forsteriteEquationOfState.solidReferenceViscosityPascalSeconds,
                       thermodynamics::forsteriteEquationOfState.solidReferencePressurePascals, 1750.0,
                       thermodynamics::forsteriteEquationOfState.solidActivationEnergyJoulesPerMole,
                       thermodynamics::forsteriteEquationOfState.activationVolumeCubicMetersPerMole,
                       thermodynamics::forsteriteEquationOfState.solidReferenceTemperatureKelvin,
                       thermodynamics::forsteriteEquationOfState.solidReferencePressurePascals),
                   columnMantle::minimumConvectingMantleViscosityPascalSeconds,
                   columnMantle::maximumConvectingMantleViscosityPascalSeconds);
    const double lowerCrustHelperViscosity =
        columnTectonics::computeLowerCrustFelsicViscosityPascalSeconds(980.0, 1.2e9);
    const double lowerCrustSharedViscosity =
        std::clamp(rheology::computePressureTemperatureCreepViscosityPascalSeconds(
                       columnTectonics::lowerCrustReferenceViscosityPascalSeconds, 1.2e9, 980.0,
                       columnTectonics::lowerCrustActivationEnergyJoulesPerMole,
                       thermodynamics::felsicEquationOfState.activationVolumeCubicMetersPerMole,
                       columnTectonics::lowerCrustReferenceTemperatureKelvin,
                       thermodynamics::felsicEquationOfState.solidReferencePressurePascals),
                   columnTectonics::minimumLowerCrustViscosityPascalSeconds,
                   columnTectonics::maximumLowerCrustViscosityPascalSeconds);
    requireSimulationCondition(failures, mantleHelperViscosity == mantleSharedViscosity,
                               "Upper-mantle viscosity matches shared SolidCreepViscosity bit-for-bit");
    requireSimulationCondition(failures, lowerCrustHelperViscosity == lowerCrustSharedViscosity,
                               "Lower-crust viscosity matches shared SolidCreepViscosity bit-for-bit");
}

void checkSubcycleWaterLoadedElevationConsistency(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 3U;
    parameters.seed = 0U;
    parameters.mixingAmplitude = 0.0;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Task 7 subcycle water-load fixture initializes");
    if (!columns) {
        return;
    }

    const auto& grid = *columns->grid;
    const std::uint32_t cellCount = columns->columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool isOcean = grid.cellDirections[cellIndex].coordinateX < 0.0;
        configureThermalColumnState(*columns, cellIndex, 285.0, 1600.0, 520.0, isOcean ? 80'000.0 : 120'000.0, 7'000.0,
                                    isOcean ? 0.0 : 30'000.0, 0.0);
        columns->waterMassKilograms[cellIndex] =
            isOcean ? (3'500.0 * waterDensity * grid.cellAreasSquareMeters[cellIndex]) : 0.0;
    }
    const std::vector<double> originalWaterMass = columns->waterMassKilograms;
    const double authoritativeWaterVolume =
        columnTectonics::detail::computeAuthoritativeLiquidWaterVolumeCubicMeters(*columns);

    std::uint32_t upliftedOceanCell = cellCount;
    std::uint32_t subsidedContinentCell = cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (upliftedOceanCell == cellCount && columns->waterMassKilograms[cellIndex] > 0.0) {
            upliftedOceanCell = cellIndex;
        } else if (subsidedContinentCell == cellCount && columns->waterMassKilograms[cellIndex] == 0.0) {
            subsidedContinentCell = cellIndex;
        }
    }
    requireSimulationCondition(failures, upliftedOceanCell < cellCount && subsidedContinentCell < cellCount,
                               "Located ocean and continent cells for subcycle water-load check");
    if (upliftedOceanCell == cellCount || subsidedContinentCell == cellCount) {
        return;
    }

    // Simulate rapid mid-step tectonic uplift on an ocean cell and subsidence on a continent cell without mutating
    // waterMassKilograms.
    configureThermalColumnState(*columns, upliftedOceanCell, 285.0, 1600.0, 520.0, 120'000.0, 7'000.0, 32'000.0, 0.0);
    configureThermalColumnState(*columns, subsidedContinentCell, 285.0, 1600.0, 520.0, 80'000.0, 7'000.0, 0.0, 0.0);
    planetColumns::computeColumnIsostasy(*columns);
    const double staleUpliftedElevation = columns->elevationMeters[upliftedOceanCell];
    const double staleSubsidedElevation = columns->elevationMeters[subsidedContinentCell];

    std::vector<double> scratchDryElevations;
    columnTectonics::detail::refreshSubcycleWaterLoadedElevation(*columns, authoritativeWaterVolume,
                                                                 scratchDryElevations);
    const double refreshedUpliftedElevation = columns->elevationMeters[upliftedOceanCell];
    const double refreshedSubsidedElevation = columns->elevationMeters[subsidedContinentCell];
    if (currentTest.verbose) {
        std::printf("  [Task 7 subcycle water load] uplifted %.1f -> %.1f m | subsided %.1f -> %.1f m\n",
                    staleUpliftedElevation, refreshedUpliftedElevation, staleSubsidedElevation,
                    refreshedSubsidedElevation);
    }
    requireSimulationCondition(
        failures,
        doubleVectorsBitwiseIdentical(columns->waterMassKilograms, originalWaterMass) &&
            refreshedUpliftedElevation > staleUpliftedElevation + 500.0 &&
            refreshedSubsidedElevation < staleSubsidedElevation - 500.0,
        "Subcycle water-loaded elevation refresh sheds stale ocean load on uplifted cells and loads newly subsided "
        "basins without mutating authoritative waterMassKilograms");

    // Verify safeguarded bracketed Newton-secant-bisection sea-level solver matches an independent 52-iteration pure
    // bisection reference to < 1e-9 m across smooth, shelf-kink, all-wet global ocean, and tiny-puddle regimes, and
    // preserves exact 1T == 4T bitwise parity.
    {
        core::WorkQueue parityWorkQueue(4U);
        constexpr double waterLoadFactor = waterDensity / planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
        constexpr double waterLoadVolumeFactor = 1.0 / (1.0 - waterLoadFactor);
        const auto computePureBisectionReferenceElevations = [&](const planetColumns::PlanetColumns& baseState,
                                                                 double targetWaterVolumeCubicMeters) {
            const auto& referenceGrid = *baseState.grid;
            const std::uint32_t count = baseState.columnCount();
            std::vector<double> dryElevations(count, 0.0);
            double minimumDry = std::numeric_limits<double>::infinity();
            double maximumDry = -std::numeric_limits<double>::infinity();
            double totalArea = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < count; ++cellIndex) {
                const double area = std::max(referenceGrid.cellAreasSquareMeters[cellIndex], 1.0);
                const double priorDepth =
                    std::max(0.0, baseState.waterMassKilograms[cellIndex]) / (area * waterDensity);
                const double dryElevation = baseState.elevationMeters[cellIndex] + waterLoadFactor * priorDepth;
                dryElevations[cellIndex] = dryElevation;
                minimumDry = std::min(minimumDry, dryElevation);
                maximumDry = std::max(maximumDry, dryElevation);
                totalArea += area;
            }
            double lowSeaLevel = minimumDry;
            double highSeaLevel =
                maximumDry + (targetWaterVolumeCubicMeters / std::max(totalArea * waterLoadVolumeFactor, 1.0)) + 1.0;
            for (int iteration = 0; iteration < 52; ++iteration) {
                const double midSeaLevel = 0.5 * (lowSeaLevel + highSeaLevel);
                double submergedVolume = 0.0;
                for (std::uint32_t cellIndex = 0U; cellIndex < count; ++cellIndex) {
                    if (midSeaLevel > dryElevations[cellIndex]) {
                        submergedVolume += referenceGrid.cellAreasSquareMeters[cellIndex] *
                                           (midSeaLevel - dryElevations[cellIndex]) * waterLoadVolumeFactor;
                    }
                }
                if (submergedVolume < targetWaterVolumeCubicMeters) {
                    lowSeaLevel = midSeaLevel;
                } else {
                    highSeaLevel = midSeaLevel;
                }
            }
            const double seaLevel = 0.5 * (lowSeaLevel + highSeaLevel);
            std::vector<double> loadedElevations(count, 0.0);
            double weightedSum = 0.0;
            double totalSolidAngle = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < count; ++cellIndex) {
                const double loadedDepth = seaLevel > dryElevations[cellIndex]
                                               ? ((seaLevel - dryElevations[cellIndex]) * waterLoadVolumeFactor)
                                               : 0.0;
                loadedElevations[cellIndex] = dryElevations[cellIndex] - waterLoadFactor * loadedDepth;
                const double solidAngle = referenceGrid.cellSolidAnglesSteradians[cellIndex];
                weightedSum += solidAngle * loadedElevations[cellIndex];
                totalSolidAngle += solidAngle;
            }
            const double meanShift = totalSolidAngle > 0.0 ? (weightedSum / totalSolidAngle) : 0.0;
            for (double& elevation : loadedElevations) {
                elevation -= meanShift;
            }
            return loadedElevations;
        };

        double worstCaseDifferenceMeters = 0.0;
        bool allRegimesBitwiseParity = true;
        for (const double volumeScale : {1.0, 0.55, 5.0, 1.0e-4}) {
            const double regimeVolume = authoritativeWaterVolume * volumeScale;
            const std::vector<double> referenceElevations =
                computePureBisectionReferenceElevations(*columns, regimeVolume);
            auto singleThreadState = *columns;
            auto multiThreadState = *columns;
            std::vector<double> scratchSingle;
            std::vector<double> scratchMulti;
            columnTectonics::detail::refreshSubcycleWaterLoadedElevation(singleThreadState, regimeVolume, scratchSingle,
                                                                         nullptr);
            columnTectonics::detail::refreshSubcycleWaterLoadedElevation(multiThreadState, regimeVolume, scratchMulti,
                                                                         &parityWorkQueue);
            allRegimesBitwiseParity &=
                doubleVectorsBitwiseIdentical(singleThreadState.elevationMeters, multiThreadState.elevationMeters);
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                worstCaseDifferenceMeters =
                    std::max(worstCaseDifferenceMeters,
                             std::abs(singleThreadState.elevationMeters[cellIndex] - referenceElevations[cellIndex]));
            }
        }
        requireSimulationCondition(
            failures, worstCaseDifferenceMeters < 1.0e-9 && allRegimesBitwiseParity,
            "Safeguarded Newton-secant-bisection subcycle water-load refresh matches 52-iteration pure bisection to < "
            "1e-9 m across smooth, shelf-kink, global-ocean, and puddle regimes with exact 1T == 4T bitwise parity");

        auto nonFiniteVolumeState = *columns;
        std::vector<double> scratchNonFinite;
        columnTectonics::detail::refreshSubcycleWaterLoadedElevation(
            nonFiniteVolumeState, std::numeric_limits<double>::infinity(), scratchNonFinite, nullptr);
        requireSimulationCondition(
            failures, doubleVectorsBitwiseIdentical(nonFiniteVolumeState.elevationMeters, columns->elevationMeters),
            "Subcycle water-load refresh ignores non-finite (+Inf) water volume without corrupting elevations");
    }

    // Verify evolveColumnTectonics(..., refreshIsostasy = true) ALWAYS restores authoritative elevationMeters
    // consistent with columns.waterMassKilograms on exit across both Deep-Time (5 Myr wet L4 subduction) and Day-Time
    // (1 yr secular step with an 800 m inland lake), leaving zero phantom bedrock discrepancy for downstream
    // hydrosphere re-leveling.
    auto measureAuthoritativeBedrockMismatchMeters = [](const planetColumns::PlanetColumns& state) -> double {
        planetColumns::PlanetColumns referenceCopy = state;
        planetColumns::computeColumnIsostasy(referenceCopy);
        const auto& stateGrid = *state.grid;
        const std::uint32_t count = state.columnCount();
        constexpr double waterLoadFactor = planetColumns::referenceWaterDensityKilogramsPerCubicMeter /
                                           planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
        double actualWeightedMean = 0.0;
        double referenceWeightedMean = 0.0;
        double totalSolidAngle = 0.0;
        std::vector<double> actualUnloaded(count, 0.0);
        std::vector<double> referenceUnloaded(count, 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < count; ++cellIndex) {
            const double area = std::max(stateGrid.cellAreasSquareMeters[cellIndex], 1.0);
            const double currentWaterDepthMeters =
                std::max(0.0, state.waterMassKilograms[cellIndex]) / (area * waterDensity);
            const double waterDepressionMeters = waterLoadFactor * currentWaterDepthMeters;
            actualUnloaded[cellIndex] = state.elevationMeters[cellIndex] + waterDepressionMeters;
            referenceUnloaded[cellIndex] = referenceCopy.elevationMeters[cellIndex] + waterDepressionMeters;
            const double solidAngle = stateGrid.cellSolidAnglesSteradians[cellIndex];
            actualWeightedMean += solidAngle * actualUnloaded[cellIndex];
            referenceWeightedMean += solidAngle * referenceUnloaded[cellIndex];
            totalSolidAngle += solidAngle;
        }
        const double meanActual = totalSolidAngle > 0.0 ? (actualWeightedMean / totalSolidAngle) : 0.0;
        const double meanReference = totalSolidAngle > 0.0 ? (referenceWeightedMean / totalSolidAngle) : 0.0;
        double maximumErrorMeters = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < count; ++cellIndex) {
            maximumErrorMeters = std::max(maximumErrorMeters, std::abs((actualUnloaded[cellIndex] - meanActual) -
                                                                       (referenceUnloaded[cellIndex] - meanReference)));
        }
        return maximumErrorMeters;
    };

    planetColumns::PlanetParameters deepTimeParameters{};
    deepTimeParameters.subdivisionLevel = 4U;
    deepTimeParameters.seed = 0U;
    deepTimeParameters.mixingAmplitude = 0.0;
    auto deepTimeColumns = planetEvolution::initializePlanetColumns(deepTimeParameters);
    requireSimulationCondition(failures, deepTimeColumns.has_value(), "Task 7 Deep-Time wet L4 fixture initializes");
    if (deepTimeColumns) {
        const auto& deepGrid = *deepTimeColumns->grid;
        const std::uint32_t deepCount = deepTimeColumns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < deepCount; ++cellIndex) {
            const bool isContinent = deepGrid.cellDirections[cellIndex].coordinateX > 0.15;
            configureThermalColumnState(*deepTimeColumns, cellIndex, 285.0, 1600.0, 540.0,
                                        isContinent ? 150'000.0 : 85'000.0, 7'000.0, isContinent ? 36'000.0 : 0.0,
                                        isContinent ? 90'000.0 : 0.0);
            deepTimeColumns->waterMassKilograms[cellIndex] =
                isContinent ? 0.0 : (3'500.0 * waterDensity * deepGrid.cellAreasSquareMeters[cellIndex]);
            deepTimeColumns->brittleDamage[cellIndex] =
                std::abs(deepGrid.cellDirections[cellIndex].coordinateX - 0.15) < 0.12 ? 0.70 : 0.0;
        }
        planetColumns::computeColumnIsostasy(*deepTimeColumns);
        const std::vector<double> waterBeforeDeep = deepTimeColumns->waterMassKilograms;
        const time::PhysicalInterval deepInterval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds)},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
        };
        const auto deepResult =
            columnTectonics::evolveColumnTectonics(*deepTimeColumns, deepInterval, {}, nullptr, nullptr, true);
        const double deepMismatchMeters =
            deepResult.has_value() ? measureAuthoritativeBedrockMismatchMeters(*deepTimeColumns) : 1.0e9;

        // Day-Time (1 yr) secular step with an 800 m inland lake perched on high continental plateau + ocean.
        auto dayTimeColumns = *deepTimeColumns;
        for (std::uint32_t cellIndex = 0U; cellIndex < deepCount; ++cellIndex) {
            if (deepGrid.cellDirections[cellIndex].coordinateX > 0.75) {
                dayTimeColumns.waterMassKilograms[cellIndex] =
                    800.0 * waterDensity * deepGrid.cellAreasSquareMeters[cellIndex];
            }
        }
        planetColumns::computeColumnIsostasy(dayTimeColumns);
        const std::vector<double> waterBeforeDay = dayTimeColumns.waterMassKilograms;
        const time::PhysicalInterval dayInterval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds +
                                                                         5.0e6 * chronology::secondsPerJulianYear)},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(chronology::secondsPerJulianYear)},
        };
        const auto dayResult =
            columnTectonics::evolveColumnTectonics(dayTimeColumns, dayInterval, {}, nullptr, nullptr, true);
        const double dayMismatchMeters =
            dayResult.has_value() ? measureAuthoritativeBedrockMismatchMeters(dayTimeColumns) : 1.0e9;
        if (currentTest.verbose) {
            std::printf("  [Task 7 exit consistency] deep5MyrMismatch=%.3e m | day1YrInlandLakeMismatch=%.3e m\n",
                        deepMismatchMeters, dayMismatchMeters);
        }
        requireSimulationCondition(
            failures,
            deepResult.has_value() && dayResult.has_value() &&
                doubleVectorsBitwiseIdentical(deepTimeColumns->waterMassKilograms, waterBeforeDeep) &&
                doubleVectorsBitwiseIdentical(dayTimeColumns.waterMassKilograms, waterBeforeDay) &&
                deepMismatchMeters < 1.0e-9 && dayMismatchMeters < 1.0e-9,
            "evolveColumnTectonics restores water-consistent authoritative isostasy on exit (< 1e-9 m) for both "
            "Deep-Time 5 Myr wet subduction and Day-Time 1 yr inland-lake secular steps");
    }
}

void checkDeAliasedSeedSpectrumArcheanBasaltTtgAndDeterminism(int& failures) {
    // 8A: Voronoi Nyquist band-limiting across L4, L5, L6 strictly zeros modes at/above 0.78 * k_Nyquist.
    for (const std::uint32_t level : {4U, 5U, 6U}) {
        planetColumns::PlanetParameters parameters{};
        parameters.subdivisionLevel = level;
        parameters.seed = 42U;
        auto columns = planetEvolution::initializePlanetColumns(parameters);
        requireSimulationCondition(failures, columns.has_value(), "Task 8A seeded grid initializes");
        if (!columns) {
            continue;
        }
        const double nyquist = planetColumns::computeVoronoiNyquistAngularWavenumber(*columns->grid);
        const double passWeight = planetColumns::computeSeedWaveAntiAliasingWeight(0.50 * nyquist, nyquist);
        const double transitionWeight = planetColumns::computeSeedWaveAntiAliasingWeight(0.665 * nyquist, nyquist);
        const double stopWeight = planetColumns::computeSeedWaveAntiAliasingWeight(0.78 * nyquist, nyquist);
        const double superNyquistWeight = planetColumns::computeSeedWaveAntiAliasingWeight(1.50 * nyquist, nyquist);
        requireSimulationCondition(
            failures,
            nyquist > 10.0 && passWeight == 1.0 && transitionWeight > 0.1 && transitionWeight < 0.9 &&
                stopWeight == 0.0 && superNyquistWeight == 0.0,
            "Voronoi seed anti-aliasing kernel preserves low modes and strictly eliminates >= 0.78 * k_Nyquist "
            "aliasing");
    }

    // 8B: Physical basalt-melting Archean TTG converts thickened hydrated basalt -> 30% felsic + 70% restite -> mantle
    //     independent of lithosphereFabric, while thin 7 km basalt yields exact 0.0 (no mantle alchemy).
    planetColumns::PlanetParameters ttgParameters{};
    ttgParameters.subdivisionLevel = 3U;
    ttgParameters.seed = 0U;
    ttgParameters.mixingAmplitude = 0.0;
    auto runBasaltTtgCase = [&](double initialBasaltMeters) {
        auto columns = planetEvolution::initializePlanetColumns(ttgParameters);
        for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
            configureThermalColumnState(*columns, cellIndex, 280.0, 1830.0, 700.0, 45'000.0, 7'000.0, 0.0, 0.0);
            columns->lithosphereFabric[cellIndex] = 0.0;
        }
        configureThermalColumnState(*columns, 0U, 280.0, 1920.0, 700.0, 45'000.0, initialBasaltMeters, 0.0, 0.0);
        columns->lithosphereFabric[0U] = 0.0;
        const auto balanceBefore = planetColumns::computePlanetColumnBalance(*columns);
        const double basaltBefore = columns->basaltMassKilograms[0U];
        const double felsicBefore = columns->felsicMassKilograms[0U];
        const double mantleBefore = columns->mantleMassKilograms[0U];
        columnTectonics::CrustalDifferentiationWorkspace workspace{};
        columnTectonics::ColumnTectonicsStepSummary summary{};
        columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.0, 0.0, workspace, summary, nullptr, nullptr,
                                                            0.15, 0.0);
        const auto balanceAfter = planetColumns::computePlanetColumnBalance(*columns);
        struct TtgOutcome {
            double basaltLoss = 0.0;
            double felsicGain = 0.0;
            double mantleGain = 0.0;
            double relativeMassDrift = 0.0;
            double relativeEnergyDrift = 0.0;
        };
        return TtgOutcome{
            .basaltLoss = basaltBefore - columns->basaltMassKilograms[0U],
            .felsicGain = columns->felsicMassKilograms[0U] - felsicBefore,
            .mantleGain = columns->mantleMassKilograms[0U] - mantleBefore,
            .relativeMassDrift = std::abs(balanceAfter.totalMassKilograms - balanceBefore.totalMassKilograms) /
                                 std::max(balanceBefore.totalMassKilograms, 1.0),
            .relativeEnergyDrift = std::abs(balanceAfter.totalEnergyJoules - balanceBefore.totalEnergyJoules) /
                                   std::max(std::abs(balanceBefore.totalEnergyJoules), 1.0),
        };
    };
    const auto thickBasaltTtg = runBasaltTtgCase(18'000.0);
    const auto thinBasaltTtg = runBasaltTtgCase(7'000.0);
    const double felsicFraction =
        thickBasaltTtg.basaltLoss > 0.0 ? (thickBasaltTtg.felsicGain / thickBasaltTtg.basaltLoss) : 0.0;
    const double restiteFraction =
        thickBasaltTtg.basaltLoss > 0.0 ? (thickBasaltTtg.mantleGain / thickBasaltTtg.basaltLoss) : 0.0;
    if (currentTest.verbose) {
        std::printf("  [Task 8B basalt TTG] thickBasaltLoss=%.3e kg felsicFrac=%.4f restiteFrac=%.4f thinGain=%.1e\n",
                    thickBasaltTtg.basaltLoss, felsicFraction, restiteFraction, thinBasaltTtg.felsicGain);
    }
    requireSimulationCondition(
        failures,
        thickBasaltTtg.basaltLoss > 1.0e17 && std::abs(felsicFraction - 0.30) < 1.0e-12 &&
            std::abs(restiteFraction - 0.70) < 1.0e-12 && thickBasaltTtg.relativeMassDrift < 1.0e-13 &&
            thickBasaltTtg.relativeEnergyDrift < 1.0e-13 && thinBasaltTtg.felsicGain == 0.0 &&
            thinBasaltTtg.basaltLoss == 0.0,
        "Archean TTG converts thickened hydrated basalt into exact 30% felsic + 70% dense mantle restite regardless "
        "of lithosphereFabric while normal 7 km basalt yields exact 0.0");

    // Full coupled VerifyPlanetColumnStep conservation & 1T == 4T bitwise determinism on wet L4 Earth.
    planetColumns::PlanetParameters coupledParameters{};
    coupledParameters.subdivisionLevel = 4U;
    coupledParameters.seed = 42U;
    coupledParameters.enableAtmosphere = true;
    auto coupledColumns = planetEvolution::initializePlanetColumns(coupledParameters);
    requireSimulationCondition(failures, coupledColumns.has_value(), "Coupled L4 parity fixture initializes");
    if (!coupledColumns) {
        return;
    }
    const auto& grid = *coupledColumns->grid;
    const std::uint32_t cellCount = coupledColumns->columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool isContinent = grid.cellDirections[cellIndex].coordinateX > 0.25;
        configureThermalColumnState(*coupledColumns, cellIndex, 285.0, 1620.0, 560.0,
                                    isContinent ? 150'000.0 : 80'000.0, 7'000.0, isContinent ? 40'000.0 : 0.0,
                                    isContinent ? 90'000.0 : 0.0);
        coupledColumns->waterMassKilograms[cellIndex] =
            isContinent ? 0.0 : (3'500.0 * waterDensity * grid.cellAreasSquareMeters[cellIndex]);
        coupledColumns->brittleDamage[cellIndex] =
            std::abs(grid.cellDirections[cellIndex].coordinateX - 0.25) < 0.20 ? 0.75 : 0.0;
    }
    planetColumns::computeColumnIsostasy(*coupledColumns);

    const time::PhysicalInterval stepInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
    };
    const auto singleThreadResult = planetEvolution::advancePlanetColumns(*coupledColumns, stepInterval);
    core::WorkQueue workQueue(4U);
    planetEvolution::PlanetStepInputs multiThreadInputs{};
    multiThreadInputs.workQueue = &workQueue;
    const auto multiThreadResult =
        planetEvolution::advancePlanetColumns(*coupledColumns, stepInterval, multiThreadInputs);
    if (currentTest.verbose && (!singleThreadResult || !multiThreadResult)) {
        std::printf("  [Coupled L4 error] single=%s | multi=%s\n",
                    singleThreadResult ? "OK" : singleThreadResult.error().c_str(),
                    multiThreadResult ? "OK" : multiThreadResult.error().c_str());
    }
    requireSimulationCondition(failures, singleThreadResult.has_value() && multiThreadResult.has_value(),
                               "Coupled L4 wet subduction/orogeny step succeeds on 1T and 4T");
    if (singleThreadResult && multiThreadResult) {
        const auto verifiedSingle = planetColumns::verifyPlanetColumnStep(*coupledColumns, singleThreadResult->columns);
        const bool bitwiseEqual =
            doubleVectorsBitwiseIdentical(singleThreadResult->columns.basaltMassKilograms,
                                          multiThreadResult->columns.basaltMassKilograms) &&
            doubleVectorsBitwiseIdentical(singleThreadResult->columns.felsicMassKilograms,
                                          multiThreadResult->columns.felsicMassKilograms) &&
            doubleVectorsBitwiseIdentical(singleThreadResult->columns.mantleMassKilograms,
                                          multiThreadResult->columns.mantleMassKilograms) &&
            doubleVectorsBitwiseIdentical(singleThreadResult->columns.crustInternalEnergyJoules,
                                          multiThreadResult->columns.crustInternalEnergyJoules) &&
            doubleVectorsBitwiseIdentical(singleThreadResult->columns.mantleInternalEnergyJoules,
                                          multiThreadResult->columns.mantleInternalEnergyJoules) &&
            doubleVectorsBitwiseIdentical(singleThreadResult->columns.lithosphereThicknessMeters,
                                          multiThreadResult->columns.lithosphereThicknessMeters) &&
            doubleVectorsBitwiseIdentical(
                singleThreadResult->columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter,
                multiThreadResult->columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter) &&
            doubleVectorsBitwiseIdentical(singleThreadResult->columns.elevationMeters,
                                          multiThreadResult->columns.elevationMeters);
        requireSimulationCondition(
            failures, verifiedSingle.has_value() && bitwiseEqual,
            "Coupled L4 wet subduction/orogeny step passes VerifyPlanetColumnStep conservation and exact 1T == 4T "
            "bitwise determinism");
    }
}

void checkArcheanRidgeProtectionTrenchOffscrapingAndCratonKeelStability(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 3U;
    parameters.seed = 0U;
    parameters.mixingAmplitude = 0.0;
    parameters.enableAtmosphere = true;

    // 1. Positively buoyant hot Archean damaged 20 km spreading ridge (slabLoad == 0) emits exact 0.0 kg fake arc
    //    felsic and retains equilibrium Archean MORB thickness rather than self-recycling in an infinite loop.
    {
        auto columns = planetEvolution::initializePlanetColumns(parameters);
        requireSimulationCondition(failures, columns.has_value(), "Archean ridge protection fixture initializes");
        if (columns) {
            const auto& grid = *columns->grid;
            for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
                configureThermalColumnState(*columns, cellIndex, 300.0, 1850.0, 620.0, 28'000.0, 20'000.0, 0.0, 0.0);
                columns->waterMassKilograms[cellIndex] = 3'000.0 *
                                                         planetColumns::referenceWaterDensityKilogramsPerCubicMeter *
                                                         grid.cellAreasSquareMeters[cellIndex];
                columns->brittleDamage[cellIndex] = 0.90;
                columns->slabPullLoadKilogramsPerSquareMeter[cellIndex] = 0.0;
            }
            const double initialBasaltMass = columns->basaltMassKilograms[0U];
            const double stepDuration = 1.0e6 * chronology::secondsPerJulianYear;
            const double ridgeRateFactor =
                1.0 - std::exp(-stepDuration / columnTectonics::ridgeDecompressionEmplacementTimescaleSeconds);
            const double subductionRateFactor =
                1.0 - std::exp(-stepDuration / columnTectonics::subductionRecyclingTimescaleSeconds);
            columnTectonics::CrustalDifferentiationWorkspace workspace{};
            columnTectonics::ColumnTectonicsStepSummary summary{};
            columnTectonics::differentiateCrustalColumnsSubstep(*columns, ridgeRateFactor, subductionRateFactor,
                                                                workspace, summary, nullptr, nullptr, 0.0, 0.0, nullptr,
                                                                {}, {}, {}, 5.0e8 * chronology::secondsPerJulianYear);
            requireSimulationCondition(
                failures,
                summary.arcFelsicProducedKilograms == 0.0 && columns->felsicMassKilograms[0U] == 0.0 &&
                    columns->basaltMassKilograms[0U] >= initialBasaltMass * 0.999,
                "Buoyant Archean damaged 20 km ridge (slabLoad == 0) emits exact 0.0 kg fake arc felsic and retains "
                "equilibrium MORB");
        }
    }

    // 2. Continental-backstop trench sediment offscraping (Hilde 1983; von Huene & Scholl 1991; Clift & Vannucchi
    //    2004): thick >500 m trench veneer offscrapes conservatively onto a continental backstop while an
    //    intra-oceanic overriding plate (felsic == 0) subducts the veneer without continental accretion.
    {
        auto runOffscrapingCase = [&](bool continentalBackstop) {
            auto columns = planetEvolution::initializePlanetColumns(parameters);
            const auto& grid = *columns->grid;
            const std::uint32_t cellCount = columns->columnCount();
            const std::size_t edgeCount = columns->edgeCount();
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const bool isOverriding = grid.cellDirections[cellIndex].coordinateX >= 0.0;
                configureThermalColumnState(*columns, cellIndex, 280.0, 1600.0, 520.0,
                                            isOverriding ? 60'000.0 : 120'000.0, 7'000.0,
                                            isOverriding ? (continentalBackstop ? 35'000.0 : 0.0) : 2'000.0,
                                            isOverriding && continentalBackstop ? 20'000.0 : 0.0);
                columns->brittleDamage[cellIndex] = 0.85;
            }
            planetColumns::computeColumnIsostasy(*columns);
            std::vector<double> edgeNormalVelocity(edgeCount, 0.0);
            std::vector<double> edgeConvergence(edgeCount, 0.0);
            std::vector<double> edgeYield(edgeCount, 0.0);
            const double convergentSpeed = 0.04 / chronology::secondsPerJulianYear;
            for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const bool firstOverriding = grid.cellDirections[edge.firstCellIndex].coordinateX >= 0.0;
                const bool secondOverriding = grid.cellDirections[edge.secondCellIndex].coordinateX >= 0.0;
                if (firstOverriding == secondOverriding) {
                    continue;
                }
                edgeNormalVelocity[edgeIndex] = firstOverriding ? (-0.5 * convergentSpeed) : (0.5 * convergentSpeed);
                edgeConvergence[edgeIndex] = convergentSpeed;
                edgeYield[edgeIndex] = 0.85;
            }
            double overridingFelsicBefore = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (grid.cellDirections[cellIndex].coordinateX >= 0.0) {
                    overridingFelsicBefore += columns->felsicMassKilograms[cellIndex];
                }
            }
            const auto balanceBefore = planetColumns::computePlanetColumnBalance(*columns);
            columnTectonics::ColumnTectonicsStepSummary summary{};
            columnTectonics::advectAndDifferentiateCrustalColumns(
                *columns, edgeNormalVelocity, 2.0e6 * chronology::secondsPerJulianYear, 4U, summary, nullptr, {},
                nullptr, chronology::planetGenerationEnd.epochSeconds, edgeConvergence, edgeYield);
            const auto balanceAfter = planetColumns::computePlanetColumnBalance(*columns);
            double overridingFelsicAfter = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (grid.cellDirections[cellIndex].coordinateX >= 0.0) {
                    overridingFelsicAfter += columns->felsicMassKilograms[cellIndex];
                }
            }
            struct OffscrapingOutcome {
                double overridingFelsicGainKilograms = 0.0;
                double relativeMassDrift = 0.0;
                double relativeEnergyDrift = 0.0;
            };
            return OffscrapingOutcome{
                .overridingFelsicGainKilograms = overridingFelsicAfter - overridingFelsicBefore,
                .relativeMassDrift = std::abs(balanceAfter.totalMassKilograms - balanceBefore.totalMassKilograms) /
                                     std::max(balanceBefore.totalMassKilograms, 1.0),
                .relativeEnergyDrift = std::abs(balanceAfter.totalEnergyJoules - balanceBefore.totalEnergyJoules) /
                                       std::max(std::abs(balanceBefore.totalEnergyJoules), 1.0),
            };
        };
        const auto continentalOutcome = runOffscrapingCase(true);
        const auto intraOceanicOutcome = runOffscrapingCase(false);
        requireSimulationCondition(
            failures,
            continentalOutcome.overridingFelsicGainKilograms > 1.0e17 &&
                continentalOutcome.overridingFelsicGainKilograms >
                    2.0 * std::max(intraOceanicOutcome.overridingFelsicGainKilograms, 0.0) &&
                continentalOutcome.relativeMassDrift < 1.0e-13 && continentalOutcome.relativeEnergyDrift < 1.0e-13 &&
                intraOceanicOutcome.relativeMassDrift < 1.0e-13 && intraOceanicOutcome.relativeEnergyDrift < 1.0e-13,
            "Continental-backstop trenches offscrape thick >500 m sediment veneers conservatively (< 1e-13 drift) "
            "while intra-oceanic trenches remain predominantly non-accretionary");
    }

    // 3. Archean cratonic shield (48 km total crust, P_Moho < 1.80 GPa) retains 100% of its 90 km cratonic keel, and
    //    bottom-up delamination of fertile lower lithosphere on a 70 km orogen preserves an upper 15 km depleted keel
    //    whenever post-delamination H_L remains deeper than H_c + H_keel.
    {
        auto columns = planetEvolution::initializePlanetColumns(parameters);
        if (columns) {
            for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
                configureThermalColumnState(*columns, cellIndex, 275.0, 1600.0, 560.0, 90'000.0, 7'000.0, 0.0, 0.0);
            }
            configureThermalColumnState(*columns, 0U, 275.0, 1600.0, 560.0, 160'000.0, 6'000.0, 42'000.0, 90'000.0);
            configureThermalColumnState(*columns, 1U, 275.0, 1600.0, 620.0, 200'000.0, 8'000.0, 62'000.0, 15'000.0);
            columnTectonics::CrustalDifferentiationWorkspace workspace{};
            columnTectonics::ColumnTectonicsStepSummary summary{};
            const double rateFactor = 1.0 - std::exp(-(1.0e6 * chronology::secondsPerJulianYear) /
                                                     columnTectonics::subductionRecyclingTimescaleSeconds);
            columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.0, rateFactor, workspace, summary, nullptr,
                                                                nullptr, 0.0, 0.0);
            const double postDelaminationSubMohoLidMeters =
                columns->lithosphereThicknessMeters[1U] -
                (columns->felsicThicknessMeters[1U] + columns->basaltThicknessMeters[1U]);
            requireSimulationCondition(
                failures,
                columns->cratonicKeelThicknessMeters[0U] == 90'000.0 &&
                    columns->lithosphereThicknessMeters[0U] == 160'000.0 &&
                    columns->lithosphereThicknessMeters[1U] < 190'000.0 &&
                    postDelaminationSubMohoLidMeters > 15'000.0 && columns->cratonicKeelThicknessMeters[1U] == 15'000.0,
                "48 km Archean craton retains 100% of its 90 km keel below 1.80 GPa and bottom-up fertile-lid "
                "delamination preserves an overlying 15 km depleted keel intact");
        }
    }
}

} // namespace

int runColumnSubductionOrogenyCoreTests() {
    int failures = 0;
    checkOneSidedEdgeSubductionAndOceanicGuard(failures);
    checkBackArcSofteningAndHydrousGeodesicArcs(failures);
    checkGravityScaledEclogiteRootDelamination(failures);
    checkLowerCrustSpreadingDecouplingAndCfl(failures);
    checkIntensiveRelaxedCrustalMassAdvection(failures);
    checkMantleMeltingLatentHeatMorbRiftRetentionAndOxicFlora(failures);
    checkSubcycleWaterLoadedElevationConsistency(failures);
    checkDeAliasedSeedSpectrumArcheanBasaltTtgAndDeterminism(failures);
    checkArcheanRidgeProtectionTrenchOffscrapingAndCratonKeelStability(failures);
    return failures;
}

} // namespace derivean::simulation::test
