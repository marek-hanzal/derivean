#pragma once

#include "MantleDiffusionTestSupport.hpp"
#include "SimulationTestSupport.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::test {

inline void verifyMantleBlockSolverPassSixRegressions(int& failureCount) {
    using namespace secularThermal;
    const auto standardGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::standardPlanetarySubdivisionLevel, planetReferenceRadiusMeters);
    const std::size_t standardCellCount = standardGrid->totalCellCount;
    const std::size_t standardEdgeCount = standardGrid->edges.size();
    MantleConvectionWorkspace standardWorkspace{};
    prepareMantleConvectionWorkspace(*standardGrid, standardWorkspace);
    const double standardBaseLengthUnit = 1.0 / standardWorkspace.maximumDiffusionGeometryFactorPerSquareMeter;
    const std::vector<double> standardUnitMasses(standardCellCount, 1.0);

    // 1. P1 underflow regression through public `advanceSecularThermalPlanet` on L=4: surface 288 K, lower 1,600 K,
    //    upper 1600 + 0.02*(i%2) K with hot cell 2561 at 1,800 K, and 0.01*upperMass HPE moved from lower to upper in
    //    cell 0 (total HPE conserved). Far-field weak-bridge blocks must never underflow PCG and halt the planet.
    auto underflowState = initializeSecularThermalPlanet(
        {.impactSeed = defaultPlanetImpactSeed, .subdivisionLevel = sphere::standardPlanetarySubdivisionLevel});
    const double totalColumnMass = mantleTotalMassKilograms / underflowState.grid->totalSurfaceAreaSquareMeters;
    const double upperMass = upperMantleMassFraction * totalColumnMass;
    const double lowerMass = lowerMantleMassFraction * totalColumnMass;
    for (std::size_t cellIndex = 0U; cellIndex < standardCellCount; ++cellIndex) {
        auto& cell = underflowState.cells[cellIndex];
        cell.surfaceTemperatureKelvin = 288.0;
        cell.lowerMantlePotentialTemperatureKelvin = 1'600.0;
        cell.mantlePotentialTemperatureKelvin =
            cellIndex == (standardCellCount - 1U) ? 1'800.0 : (1'600.0 + 0.02 * static_cast<double>(cellIndex % 2U));
        cell.upperMantleColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(cell.mantlePotentialTemperatureKelvin, upperMass);
        cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(cell.lowerMantlePotentialTemperatureKelvin, lowerMass);
        cell.mantleColumnEnthalpyJoulesPerSquareMeter =
            cell.upperMantleColumnEnthalpyJoulesPerSquareMeter + cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter;
        cell.mantleMeltFraction = computeMantleMeltFraction(cell.mantlePotentialTemperatureKelvin);
        cell.geothermalHeatFluxWattsPerSquareMeter = computeMantleGeothermalHeatFluxWattsPerSquareMeter(
            cell.mantlePotentialTemperatureKelvin, cell.surfaceTemperatureKelvin, cell.mantleMeltFraction);
        cell.thermalLithosphereThicknessMeters = computeThermalLithosphereThicknessMeters(
            cell.mantlePotentialTemperatureKelvin, cell.surfaceTemperatureKelvin,
            cell.geothermalHeatFluxWattsPerSquareMeter);
        cell.mantleDynamicViscosityPascalSeconds =
            computeMantleDynamicViscosityPascalSeconds(cell.mantlePotentialTemperatureKelvin);
    }
    const double radiogenicShift = 0.01 * upperMass;
    underflowState.cells[0U].upperMantleRadiogenicMassPerSquareMeter += radiogenicShift;
    underflowState.cells[0U].lowerMantleRadiogenicMassPerSquareMeter -= radiogenicShift;
    const bool velocityRecomputed = solveMantleConvectionVelocityField(underflowState, standardWorkspace);
    summarizeSecularThermalPlanet(underflowState, true);
    const double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const bool underflowTimelineReached = velocityRecomputed &&
                                          advanceSecularThermalPlanet(underflowState, oneMillionYearsSeconds) &&
                                          underflowState.elapsedSeconds >= oneMillionYearsSeconds;

    // 2. P2 sweep-count & ordering symmetry regression on L=4: single nextafter(1,2) perturbation at BOTH cell 0 and
    //    cell 2561 with all edges Fo=1e-4 except first incident edge of perturbed cell at Fo=2.
    bool sweepOrderingValid = true;
    for (const std::size_t perturbedCell : {std::size_t{0U}, standardCellCount - 1U}) {
        std::vector<double> sweepEdges(standardEdgeCount, 1.0e-4 * standardBaseLengthUnit);
        sweepEdges[standardGrid->cellIncidentEdgeIndices[perturbedCell][0U]] = 2.0 * standardBaseLengthUnit;
        std::vector<double> sweepUpper(standardCellCount, 1.0);
        std::vector<double> sweepLower(standardCellCount, 1.0);
        sweepUpper[perturbedCell] = std::nextafter(1.0, 2.0);
        sweepOrderingValid =
            sweepOrderingValid && applyConservativeMantleLateralDiffusion(*standardGrid, sweepEdges, standardUnitMasses,
                                                                          sweepUpper, sweepLower, standardWorkspace);
    }

    // 3. P2 isothermal stiff block driven across weak bridge: 3-cell chain (cell0 - cell1 - cell2) with input (1,0,0),
    //    Fo=(1e-3, 1e6) and Fo=(1e-24, 1e6), verified against exact closed-form 3-equation Gaussian elimination.
    const std::uint32_t chainEdgeFirst = standardGrid->cellIncidentEdgeIndices[0U][0U];
    const std::uint32_t chainMiddleCell = standardWorkspace.cellStencilNeighbors[0U];
    std::uint32_t chainEdgeSecond = standardGrid->cellIncidentEdgeIndices[chainMiddleCell][0U];
    std::uint32_t chainFarCell = standardWorkspace.cellStencilNeighbors[static_cast<std::size_t>(chainMiddleCell) * 6U];
    for (std::uint8_t slot = 0U; slot < standardGrid->cellPolygonVertexCounts[chainMiddleCell]; ++slot) {
        const std::uint32_t candidateCell =
            standardWorkspace.cellStencilNeighbors[static_cast<std::size_t>(chainMiddleCell) * 6U + slot];
        if (candidateCell != 0U) {
            chainEdgeSecond = standardGrid->cellIncidentEdgeIndices[chainMiddleCell][slot];
            chainFarCell = candidateCell;
            break;
        }
    }
    bool isothermalStiffChainValid = true;
    for (const double bridgeFourier : {1.0e-3, 1.0e-24}) {
        std::vector<double> chainEdges(standardEdgeCount, 0.0);
        chainEdges[chainEdgeFirst] = bridgeFourier * standardBaseLengthUnit;
        chainEdges[chainEdgeSecond] = 1.0e6 * standardBaseLengthUnit;
        std::vector<double> chainUpper(standardCellCount, 0.0);
        std::vector<double> chainLower(standardCellCount, 0.0);
        chainUpper[0U] = 1.0;
        chainLower[0U] = 1.0;
        const bool chainSolved = applyConservativeMantleLateralDiffusion(*standardGrid, chainEdges, standardUnitMasses,
                                                                         chainUpper, chainLower, standardWorkspace);
        const double conductanceFirst =
            chainEdges[chainEdgeFirst] * standardWorkspace.compactEdges[chainEdgeFirst].edgeGeometryRatio;
        const double conductanceSecond =
            chainEdges[chainEdgeSecond] * standardWorkspace.compactEdges[chainEdgeSecond].edgeGeometryRatio;
        const double areaZero = standardGrid->cellAreasSquareMeters[0U];
        const double areaMiddle = standardGrid->cellAreasSquareMeters[chainMiddleCell];
        const double areaFar = standardGrid->cellAreasSquareMeters[chainFarCell];
        const double reducedFar = areaFar / (areaFar + conductanceSecond);
        const double effectiveMiddle = areaMiddle + conductanceSecond * reducedFar;
        const double exactMiddle =
            (conductanceFirst * areaZero) / ((areaZero + conductanceFirst) * (effectiveMiddle + conductanceFirst) -
                                             conductanceFirst * conductanceFirst);
        if (!chainSolved || std::abs(chainUpper[chainMiddleCell] - exactMiddle) > 1.0e-6 * exactMiddle) {
            isothermalStiffChainValid = false;
        }
    }

    // 4. Local P2 #1: dynamic Higham matvec floor & bridge-driven referenceNorm on L=1 for:
    //    (a) isothermal 1,600 K / 1,700 K weakly-bridged caps at Fo_N in {1e3, 1e6}, Fo_B = 1e-3, variable masses;
    //    (b) near-uniform 1e-12*x / 1.0 caps at Fo_N in {300, 1e6}, Fo_B = 1e-3;
    //    (c) single-component zero-anomaly stiff interior at Fo_mid = 1e8.
    const auto coarseGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, planetReferenceRadiusMeters);
    const std::size_t coarseCellCount = coarseGrid->totalCellCount;
    const std::size_t coarseEdgeCount = coarseGrid->edges.size();
    MantleConvectionWorkspace coarseWorkspace{};
    prepareMantleConvectionWorkspace(*coarseGrid, coarseWorkspace);
    const double coarseBaseLengthUnit = 1.0 / coarseWorkspace.maximumDiffusionGeometryFactorPerSquareMeter;
    const std::vector<double> coarseUnitMasses(coarseCellCount, 1.0);
    const double coarseUpperMass =
        upperMantleMassFraction * (mantleTotalMassKilograms / coarseGrid->totalSurfaceAreaSquareMeters);
    std::vector<double> coarseVariableMasses(coarseCellCount, coarseUpperMass);
    std::vector<double> isothermalCapUpper(coarseCellCount, 0.0);
    std::vector<double> isothermalCapLower(coarseCellCount, 0.0);
    std::vector<double> nearUniformUpper(coarseCellCount, 0.0);
    std::vector<double> nearUniformLower(coarseCellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < coarseCellCount; ++cellIndex) {
        const auto& direction = coarseGrid->cellDirections[cellIndex];
        coarseVariableMasses[cellIndex] = (1.0 + 0.15 * direction.coordinateZ) * coarseUpperMass;
        const double capTemperature = direction.coordinateY > 0.35 ? 1'600.0 : 1'700.0;
        isothermalCapUpper[cellIndex] =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(capTemperature, coarseVariableMasses[cellIndex]);
        isothermalCapLower[cellIndex] = computeMantleColumnEnthalpyJoulesPerSquareMeter(capTemperature, 1.0);
        const double nearUniformValue = direction.coordinateY > 0.35 ? (1.0e-12 * direction.coordinateX)
                                                                     : (direction.coordinateY < -0.35 ? 1.0 : 0.0);
        nearUniformUpper[cellIndex] = nearUniformValue;
        nearUniformLower[cellIndex] = nearUniformValue;
    }
    const auto buildBridgeEdges = [&](double northFourier) {
        std::vector<double> edges(coarseEdgeCount, 1.0e-3 * coarseBaseLengthUnit);
        for (std::size_t edgeIndex = 0U; edgeIndex < coarseEdgeCount; ++edgeIndex) {
            const auto& edge = coarseWorkspace.compactEdges[edgeIndex];
            const double firstCoordinateY = coarseGrid->cellDirections[edge.firstCellIndex].coordinateY;
            const double secondCoordinateY = coarseGrid->cellDirections[edge.secondCellIndex].coordinateY;
            if (firstCoordinateY > 0.35 && secondCoordinateY > 0.35) {
                edges[edgeIndex] = northFourier * coarseBaseLengthUnit;
            } else if (firstCoordinateY < -0.35 && secondCoordinateY < -0.35) {
                edges[edgeIndex] = 0.4 * coarseBaseLengthUnit;
            }
        }
        return edges;
    };
    bool dynamicRoundingRegressionsValid = true;
    for (const double northFourier : {1.0e3, 1.0e6}) {
        auto upper = isothermalCapUpper;
        auto lower = isothermalCapLower;
        dynamicRoundingRegressionsValid =
            dynamicRoundingRegressionsValid &&
            applyConservativeMantleLateralDiffusion(*coarseGrid, buildBridgeEdges(northFourier), coarseVariableMasses,
                                                    upper, lower, coarseWorkspace);
    }
    for (const double northFourier : {300.0, 1.0e6}) {
        auto upper = nearUniformUpper;
        auto lower = nearUniformLower;
        dynamicRoundingRegressionsValid =
            dynamicRoundingRegressionsValid &&
            applyConservativeMantleLateralDiffusion(*coarseGrid, buildBridgeEdges(northFourier), coarseUnitMasses,
                                                    upper, lower, coarseWorkspace);
    }
    std::vector<double> stiffInteriorEdges(coarseEdgeCount, 1.0e8 * coarseBaseLengthUnit);
    for (std::size_t edgeIndex = 0U; edgeIndex < coarseEdgeCount; ++edgeIndex) {
        const auto& edge = coarseWorkspace.compactEdges[edgeIndex];
        if (edge.firstCellIndex == 0U || edge.secondCellIndex == 0U) {
            stiffInteriorEdges[edgeIndex] = 1.0 * coarseBaseLengthUnit;
        } else if (edge.firstCellIndex == (coarseCellCount - 1U) || edge.secondCellIndex == (coarseCellCount - 1U)) {
            stiffInteriorEdges[edgeIndex] = 0.2 * coarseBaseLengthUnit;
        }
    }
    std::vector<double> stiffInteriorUpper(coarseCellCount, 0.0);
    stiffInteriorUpper[0U] = 1.0;
    stiffInteriorUpper[coarseCellCount - 1U] =
        -coarseGrid->cellAreasSquareMeters[0U] / coarseGrid->cellAreasSquareMeters[coarseCellCount - 1U];
    auto stiffInteriorLower = stiffInteriorUpper;
    dynamicRoundingRegressionsValid =
        dynamicRoundingRegressionsValid &&
        applyConservativeMantleLateralDiffusion(*coarseGrid, stiffInteriorEdges, coarseUnitMasses, stiffInteriorUpper,
                                                stiffInteriorLower, coarseWorkspace);

    requireSimulationCondition(
        failureCount,
        underflowTimelineReached && sweepOrderingValid && isothermalStiffChainValid && dynamicRoundingRegressionsValid,
        "Underflow-scaled block PCG, forward/backward weak-bridge sweeps, isothermal stiff chains, and dynamic Higham "
        "matvec rounding floor pass across L=4 and L=1 regressions");
}

} // namespace derivean::simulation::test
