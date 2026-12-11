#pragma once

#include "MantleDiffusionTestSupport.hpp"
#include "SimulationTestSupport.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"
#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::test {

inline void verifyMantleLateralDiffusionWeakBridgeFixtures(int& failureCount) {
    using namespace secularThermal;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, planetReferenceRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    const std::size_t edgeCount = grid->edges.size();
    MantleConvectionWorkspace workspace{};
    prepareMantleConvectionWorkspace(*grid, workspace);

    const double baseLengthUnit = 1.0 / workspace.maximumDiffusionGeometryFactorPerSquareMeter;
    const double totalColumnMass = mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters;
    const double upperMass = upperMantleMassFraction * totalColumnMass;
    std::vector<double> variableUpperMasses(cellCount, upperMass);
    std::vector<std::uint32_t> northCapCells{};
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        variableUpperMasses[cellIndex] = (1.0 + 0.15 * direction.coordinateZ) * upperMass;
        if (direction.coordinateY > 0.35) {
            northCapCells.push_back(static_cast<std::uint32_t>(cellIndex));
        }
    }
    const auto buildBridgedTwoCapEdges = [&](double northFourier, double southFourier, double bridgeFourier) {
        std::vector<double> edges(edgeCount, bridgeFourier * baseLengthUnit);
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const double firstCoordinateY =
                grid->cellDirections[workspace.compactEdges[edgeIndex].firstCellIndex].coordinateY;
            const double secondCoordinateY =
                grid->cellDirections[workspace.compactEdges[edgeIndex].secondCellIndex].coordinateY;
            if (firstCoordinateY > 0.35 && secondCoordinateY > 0.35) {
                edges[edgeIndex] = northFourier * baseLengthUnit;
            } else if (firstCoordinateY < -0.35 && secondCoordinateY < -0.35) {
                edges[edgeIndex] = southFourier * baseLengthUnit;
            }
        }
        return edges;
    };
    const auto integrateSubset = [&](std::span<const double> values, std::span<const std::uint32_t> subset) {
        double sum = 0.0;
        for (const std::uint32_t cellIndex : subset) {
            sum += values[cellIndex] * grid->cellAreasSquareMeters[cellIndex];
        }
        return sum;
    };

    // 1. Strong-subcomponent conservation closure across weak bridges (Fo_bridge in {1e-24, 1e-16}) paired with
    //    stiff south caps (Fo_south in {8, 1e6, 1e8}), variable upper masses, and HPE: north-cap relative error
    //    must stay < 1e-6, north-cap inventory conserved < 1e-12, and Fo_south=1e6 written PDE residual < 1e-9.
    std::vector<double> twoScaleUpper(cellCount, 0.0);
    std::vector<double> twoScaleLower(cellCount, 0.0);
    std::vector<double> twoScaleUpperRadiogenic(cellCount, 0.0);
    std::vector<double> twoScaleLowerRadiogenic(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double specific = direction.coordinateY > 0.35
                                    ? (direction.coordinateX > 0.0 ? 2.0e-12 : 0.0)
                                    : (direction.coordinateY < -0.35 ? (direction.coordinateX > 0.0 ? 1.0 : 0.0) : 0.0);
        twoScaleUpper[cellIndex] = specific * variableUpperMasses[cellIndex];
        twoScaleLower[cellIndex] = specific;
        twoScaleUpperRadiogenic[cellIndex] = specific * variableUpperMasses[cellIndex];
        twoScaleLowerRadiogenic[cellIndex] = specific;
    }
    const double initialNorthUpperIntegral = integrateSubset(twoScaleUpper, northCapCells);
    auto disconnectedUpper = twoScaleUpper;
    auto disconnectedLower = twoScaleLower;
    auto disconnectedUpperRadiogenic = twoScaleUpperRadiogenic;
    auto disconnectedLowerRadiogenic = twoScaleLowerRadiogenic;
    bool stiffWeakBridgeValid = applyConservativeMantleLateralDiffusion(
        *grid, buildBridgedTwoCapEdges(0.4, 8.0, 0.0), variableUpperMasses, disconnectedUpper, disconnectedLower,
        workspace, disconnectedUpperRadiogenic, disconnectedLowerRadiogenic);
    for (const double southFourier : {8.0, 1.0e6, 1.0e8}) {
        for (const double bridgeFourier : {1.0e-24, 1.0e-16}) {
            const auto edges = buildBridgedTwoCapEdges(0.4, southFourier, bridgeFourier);
            auto bridgedUpper = twoScaleUpper;
            auto bridgedLower = twoScaleLower;
            auto bridgedUpperRadiogenic = twoScaleUpperRadiogenic;
            auto bridgedLowerRadiogenic = twoScaleLowerRadiogenic;
            stiffWeakBridgeValid =
                stiffWeakBridgeValid &&
                applyConservativeMantleLateralDiffusion(*grid, edges, variableUpperMasses, bridgedUpper, bridgedLower,
                                                        workspace, bridgedUpperRadiogenic, bridgedLowerRadiogenic);
            double maximumNorthSpecificError = 0.0;
            for (const std::uint32_t cellIndex : northCapCells) {
                const double inverseMass = 1.0 / variableUpperMasses[cellIndex];
                maximumNorthSpecificError = std::max(
                    maximumNorthSpecificError,
                    std::max(std::abs(bridgedUpper[cellIndex] - disconnectedUpper[cellIndex]),
                             std::abs(bridgedUpperRadiogenic[cellIndex] - disconnectedUpperRadiogenic[cellIndex])) *
                        inverseMass / 2.0e-12);
            }
            const double northConservationError =
                std::abs(integrateSubset(bridgedUpper, northCapCells) - initialNorthUpperIntegral) /
                initialNorthUpperIntegral;
            if (maximumNorthSpecificError > 1.0e-6 || northConservationError > 1.0e-12) {
                stiffWeakBridgeValid = false;
            }
            if (southFourier == 1.0e6) {
                const double residual = computeWrittenMantleDiffusionResidual(
                    *grid, workspace, edges, variableUpperMasses, twoScaleUpper, bridgedUpper);
                if (residual > 1.0e-9) {
                    stiffWeakBridgeValid = false;
                }
            }
        }
    }

    // 2. Non-zero baseline continuity across Fo_bridge=0 vs 1e-24 (both mantle enthalpy baseline 2e6 + 1e-6 vs 2e6 +
    //    1000 AND unit HPE baseline 1 + 5e-13 vs 2 -> 5e-13 relative contrast without span-floor jump activation),
    //    isolated 1e-15 cap, and multi-hop initially-undriven interior cells (b_delta,i == 0).
    const std::vector<double> unitMasses(cellCount, 1.0);
    std::vector<double> subFloorUpper(cellCount, 2.0e6);
    std::vector<double> subFloorLower(cellCount, 1.0);
    std::vector<double> isolatedTinyUpper(cellCount, 0.0);
    std::vector<double> isolatedTinyLower(cellCount, 0.0);
    std::vector<double> multiHopUpper(cellCount, 0.0);
    std::vector<double> multiHopLower(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        subFloorUpper[cellIndex] =
            direction.coordinateY > 0.35
                ? (direction.coordinateX > 0.0 ? (2.0e6 + 1.0e-6) : 2.0e6)
                : (direction.coordinateY < -0.35 ? (direction.coordinateX > 0.0 ? (2.0e6 + 1000.0) : 2.0e6) : 2.0e6);
        subFloorLower[cellIndex] =
            direction.coordinateY > 0.35
                ? (direction.coordinateX > 0.0 ? (1.0 + 5.0e-13) : 1.0)
                : (direction.coordinateY < -0.35 ? (direction.coordinateX > 0.0 ? 2.0 : 1.0) : 1.0);
        const double tinyValue = (direction.coordinateY > 0.35 && direction.coordinateX > 0.0) ? 1.0e-15 : 0.0;
        isolatedTinyUpper[cellIndex] = tinyValue;
        isolatedTinyLower[cellIndex] = tinyValue;
        const double multiHopValue =
            direction.coordinateY > 0.35
                ? (direction.coordinateX > 0.5 ? 2.0e-12 : 0.0)
                : (direction.coordinateY < -0.35 ? (direction.coordinateX > 0.0 ? 1.0 : 0.0) : 0.0);
        multiHopUpper[cellIndex] = multiHopValue;
        multiHopLower[cellIndex] = multiHopValue;
    }
    auto subFloorZeroUpper = subFloorUpper;
    auto subFloorZeroLower = subFloorLower;
    auto subFloorBridgedUpper = subFloorUpper;
    auto subFloorBridgedLower = subFloorLower;
    auto multiHopZeroUpper = multiHopUpper;
    auto multiHopZeroLower = multiHopLower;
    auto multiHopBridgedUpper = multiHopUpper;
    auto multiHopBridgedLower = multiHopLower;
    const auto isolatedTinyStart = isolatedTinyUpper;
    bool scaleAndMultiHopValid =
        applyConservativeMantleLateralDiffusion(*grid, buildBridgedTwoCapEdges(0.4, 8.0, 0.0), unitMasses,
                                                subFloorZeroUpper, subFloorZeroLower, workspace) &&
        applyConservativeMantleLateralDiffusion(*grid, buildBridgedTwoCapEdges(0.4, 8.0, 1.0e-24), unitMasses,
                                                subFloorBridgedUpper, subFloorBridgedLower, workspace) &&
        applyConservativeMantleLateralDiffusion(*grid, buildBridgedTwoCapEdges(0.4, 0.0, 0.0), unitMasses,
                                                isolatedTinyUpper, isolatedTinyLower, workspace) &&
        applyConservativeMantleLateralDiffusion(*grid, buildBridgedTwoCapEdges(0.4, 8.0, 0.0), unitMasses,
                                                multiHopZeroUpper, multiHopZeroLower, workspace) &&
        applyConservativeMantleLateralDiffusion(*grid, buildBridgedTwoCapEdges(0.4, 8.0, 1.0e-24), unitMasses,
                                                multiHopBridgedUpper, multiHopBridgedLower, workspace);
    double subFloorMaximumError = 0.0;
    double subFloorMaximumShift = 0.0;
    double subFloorLowerMaximumError = 0.0;
    double subFloorLowerMaximumShift = 0.0;
    double tinyMaximumShift = 0.0;
    double multiHopMaximumError = 0.0;
    double multiHopFarCellValue = 0.0;
    for (const std::uint32_t cellIndex : northCapCells) {
        subFloorMaximumError = std::max(
            subFloorMaximumError, std::abs(subFloorBridgedUpper[cellIndex] - subFloorZeroUpper[cellIndex]) / 1.0e-6);
        subFloorMaximumShift =
            std::max(subFloorMaximumShift, std::abs(subFloorZeroUpper[cellIndex] - subFloorUpper[cellIndex]));
        subFloorLowerMaximumError =
            std::max(subFloorLowerMaximumError,
                     std::abs(subFloorBridgedLower[cellIndex] - subFloorZeroLower[cellIndex]) / 5.0e-13);
        subFloorLowerMaximumShift =
            std::max(subFloorLowerMaximumShift, std::abs(subFloorZeroLower[cellIndex] - subFloorLower[cellIndex]));
        tinyMaximumShift =
            std::max(tinyMaximumShift, std::abs(isolatedTinyUpper[cellIndex] - isolatedTinyStart[cellIndex]));
        multiHopMaximumError = std::max(
            multiHopMaximumError, std::abs(multiHopBridgedUpper[cellIndex] - multiHopZeroUpper[cellIndex]) / 2.0e-12);
        if (grid->cellDirections[cellIndex].coordinateX < -0.3) {
            multiHopFarCellValue = std::max(multiHopFarCellValue, multiHopBridgedUpper[cellIndex]);
        }
    }
    scaleAndMultiHopValid = scaleAndMultiHopValid && subFloorMaximumShift > 5.0e-8 && subFloorMaximumError < 1.0e-3 &&
                            subFloorLowerMaximumShift > 2.0e-14 && subFloorLowerMaximumError < 1.0e-3 &&
                            tinyMaximumShift > 1.0e-17 && multiHopFarCellValue > 1.0e-16 &&
                            multiHopMaximumError < 1.0e-6;

    // 3. Small low-contrast patch (1e-4 contrast) isolated from huge high-contrast quiescent exterior (1e6 contrast).
    std::vector<double> patchEdges(edgeCount, 0.0);
    std::vector<std::uint32_t> patchCells{};
    std::vector<double> patchUpper(cellCount, 0.0);
    std::vector<double> patchLower(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double value =
            direction.coordinateY > 0.65 ? (1.0 + 1.0e-4 * direction.coordinateX) : (1.0e6 * direction.coordinateX);
        patchUpper[cellIndex] = value;
        patchLower[cellIndex] = value;
        if (direction.coordinateY > 0.65) {
            patchCells.push_back(static_cast<std::uint32_t>(cellIndex));
        }
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = workspace.compactEdges[edgeIndex];
        if (grid->cellDirections[edge.firstCellIndex].coordinateY > 0.65 &&
            grid->cellDirections[edge.secondCellIndex].coordinateY > 0.65) {
            patchEdges[edgeIndex] = 20.0 * baseLengthUnit;
        }
    }
    const auto patchStartUpper = patchUpper;
    const bool patchSolved =
        applyConservativeMantleLateralDiffusion(*grid, patchEdges, unitMasses, patchUpper, patchLower, workspace);
    const double patchResidual = computeWrittenMantleDiffusionResidual(*grid, workspace, patchEdges, {},
                                                                       patchStartUpper, patchUpper, patchCells);
    double patchMaximumShift = 0.0;
    for (const std::uint32_t cellIndex : patchCells) {
        patchMaximumShift = std::max(patchMaximumShift, std::abs(patchUpper[cellIndex] - patchStartUpper[cellIndex]));
    }

    requireSimulationCondition(
        failureCount,
        stiffWeakBridgeValid && scaleAndMultiHopValid && patchSolved && patchResidual < 1.0e-9 &&
            patchMaximumShift > 1.0e-5,
        "Strong-subcomponent conservation closure and M-matrix Block Gauss-Seidel preserve <1e-6 accuracy across weak "
        "bridges with stiff Fo=8..1e8 south caps, 5e-13/1e-15 scale invariance, multi-hop undriven cells, and "
        "low-contrast active patches");
}

} // namespace derivean::simulation::test
