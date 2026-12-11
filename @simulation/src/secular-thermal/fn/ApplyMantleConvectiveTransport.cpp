#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"
#include "secular-thermal/fn/ApplyMantleMolecularLateralConduction.hpp"
#include "secular-thermal/fn/ApplyMantleUpwindAdvection.hpp"
#include "secular-thermal/fn/ApplyMantleVerticalMixing.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"
#include "secular-thermal/fn/ReconstructCellTangentVelocities.hpp"
#include "secular-thermal/fn/ValidateDualLayerMantleFields.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::simulation::secularThermal {
namespace {

// Populates start-of-step SCVT edge velocities and symmetric local per-edge Prandtl eddy diffusion lengths
// l_e^2 = c_eddy * u_e * H_u * dt using the single-owner Perot (2000) / Ringler (2010) speed reconstruction:
//   u_e = max(|u_n,e|, 0.5 * (|u_i| + |u_j|))
// Isotropic for uniform flow, non-vanishing at upwelling/downwelling plume cores, strictly symmetric on every
// edge (preserving SPD Helmholtz diffusion), and identically zero across quiescent zero-flow regions.
// Executed before mutating transport outputs so any velocity, speed, diffusivity, or length-squared overflow
// rejects atomically.
[[nodiscard]] bool populateLocalEdgeEddyDiffusionLengthSquared(
    const sphere::VoronoiSphereGrid& grid, double stepDeltaSeconds, double surfaceGravityMetersPerSecondSquared,
    std::span<const double> startConvectionPotentialsPascals,
    std::span<const double> startDynamicViscositiesPascalSeconds, MantleConvectionWorkspace& workspace,
    bool& anyPositiveDiffusionOut) noexcept {
    anyPositiveDiffusionOut = false;
    const std::size_t edgeCount = workspace.compactEdges.size();
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& compactEdge = workspace.compactEdges[edgeIndex];
        workspace.edgeHorizontalVelocitiesMetersPerSecond[edgeIndex] =
            computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
                startConvectionPotentialsPascals[compactEdge.firstCellIndex],
                startConvectionPotentialsPascals[compactEdge.secondCellIndex],
                startDynamicViscositiesPascalSeconds[compactEdge.firstCellIndex],
                startDynamicViscositiesPascalSeconds[compactEdge.secondCellIndex],
                compactEdge.inverseCenterDistancePerMeter);
    }
    if (!reconstructCellTangentVelocitiesFromEdgeVelocities(
            grid, workspace.compactEdges, workspace.edgeHorizontalVelocitiesMetersPerSecond,
            workspace.cellTangentVelocitiesScratch, workspace.cellHorizontalSpeedsMetersPerSecond)) {
        return false;
    }

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& compactEdge = workspace.compactEdges[edgeIndex];
        const double edgeNormalSpeed = std::abs(workspace.edgeHorizontalVelocitiesMetersPerSecond[edgeIndex]);
        const double meanAdjacentCellSpeed =
            0.5 * (workspace.cellHorizontalSpeedsMetersPerSecond[compactEdge.firstCellIndex] +
                   workspace.cellHorizontalSpeedsMetersPerSecond[compactEdge.secondCellIndex]);
        if (!std::isfinite(edgeNormalSpeed) || !std::isfinite(meanAdjacentCellSpeed)) {
            return false;
        }
        const double localEdgeSpeed = std::max(edgeNormalSpeed, meanAdjacentCellSpeed);
        const double localEddyDiffusivity = computeMantleEddyLateralDiffusivitySquareMetersPerSecond(
            localEdgeSpeed, true, surfaceGravityMetersPerSecondSquared);
        const double edgeLengthSquared = localEddyDiffusivity * stepDeltaSeconds;
        if (!std::isfinite(localEddyDiffusivity) || !std::isfinite(edgeLengthSquared) || edgeLengthSquared < 0.0) {
            return false;
        }
        workspace.edgeDiffusionLengthSquaredMetersSquared[edgeIndex] = edgeLengthSquared;
        if (edgeLengthSquared > 0.0) {
            anyPositiveDiffusionOut = true;
        }
    }
    return true;
}

} // namespace

double computeConvectiveOverturningSubstepLimitSeconds(const SecularThermalPlanetState& state) noexcept {
    if (state.grid == nullptr || state.cells.size() != state.grid->totalCellCount ||
        !state.configuration.enableMantleConvection ||
        !std::isfinite(state.configuration.surfaceGravityMetersPerSecondSquared) ||
        state.configuration.surfaceGravityMetersPerSecondSquared <= 0.0 ||
        !std::isfinite(state.rootMeanSquareMantleSpeedMetersPerSecond) ||
        state.rootMeanSquareMantleSpeedMetersPerSecond <= 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    return (0.40 * mantleViscousShearLengthScaleMeters) / state.rootMeanSquareMantleSpeedMetersPerSecond;
}

bool applyConservativeMantleTransport(
    const sphere::VoronoiSphereGrid& grid, const SecularThermalConfiguration& configuration, double stepDeltaSeconds,
    std::span<const double> upperMantleColumnMasses, double referenceUpperMantleColumnMassKilogramsPerSquareMeter,
    double lowerMantleColumnMassKilogramsPerSquareMeter, std::span<const double> startConvectionPotentialsPascals,
    std::span<const double> startDynamicViscositiesPascalSeconds, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, std::span<double> upperMantleTemperaturesInOut,
    std::span<double> lowerMantleTemperaturesInOut, MantleConvectionWorkspace& workspace,
    std::span<double> upperMantleRadiogenicMassesInOut, std::span<double> lowerMantleRadiogenicMassesInOut) {
    const std::size_t cellCount = grid.totalCellCount;
    bool transportRadiogenic = false;
    if (cellCount == 0U || !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 ||
        !std::isfinite(referenceUpperMantleColumnMassKilogramsPerSquareMeter) ||
        referenceUpperMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        startConvectionPotentialsPascals.size() != cellCount ||
        startDynamicViscositiesPascalSeconds.size() != cellCount ||
        !areDualLayerMantleFieldsValid(cellCount, upperMantleColumnMasses, lowerMantleColumnMassKilogramsPerSquareMeter,
                                       upperMantleEnthalpiesInOut, lowerMantleEnthalpiesInOut,
                                       upperMantleTemperaturesInOut, lowerMantleTemperaturesInOut) ||
        !areOptionalRadiogenicSpansValid(cellCount, upperMantleRadiogenicMassesInOut, lowerMantleRadiogenicMassesInOut,
                                         transportRadiogenic)) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(startConvectionPotentialsPascals[cellIndex]) ||
            !std::isfinite(startDynamicViscositiesPascalSeconds[cellIndex]) ||
            startDynamicViscositiesPascalSeconds[cellIndex] <= 0.0) {
            return false;
        }
    }

    prepareMantleConvectionWorkspace(grid, workspace);
    const bool convectionActive = configuration.enableMantleConvection &&
                                  std::isfinite(configuration.surfaceGravityMetersPerSecondSquared) &&
                                  configuration.surfaceGravityMetersPerSecondSquared > 0.0;

    bool anyPositiveEddyDiffusion = false;
    if (convectionActive && !populateLocalEdgeEddyDiffusionLengthSquared(
                                grid, stepDeltaSeconds, configuration.surfaceGravityMetersPerSecondSquared,
                                startConvectionPotentialsPascals, startDynamicViscositiesPascalSeconds, workspace,
                                anyPositiveEddyDiffusion)) {
        return false;
    }

    // Snapshot mutable spans into reusable workspace rollback buffers so any late-stage failure (advection,
    // molecular conduction, eddy diffusion, or vertical mixing) restores all inputs bit-identically.
    std::copy(upperMantleEnthalpiesInOut.begin(), upperMantleEnthalpiesInOut.end(),
              workspace.transportRollbackUpperEnthalpies.begin());
    std::copy(lowerMantleEnthalpiesInOut.begin(), lowerMantleEnthalpiesInOut.end(),
              workspace.transportRollbackLowerEnthalpies.begin());
    std::copy(upperMantleTemperaturesInOut.begin(), upperMantleTemperaturesInOut.end(),
              workspace.transportRollbackUpperTemperatures.begin());
    std::copy(lowerMantleTemperaturesInOut.begin(), lowerMantleTemperaturesInOut.end(),
              workspace.transportRollbackLowerTemperatures.begin());
    if (transportRadiogenic) {
        std::copy(upperMantleRadiogenicMassesInOut.begin(), upperMantleRadiogenicMassesInOut.end(),
                  workspace.transportRollbackUpperRadiogenic.begin());
        std::copy(lowerMantleRadiogenicMassesInOut.begin(), lowerMantleRadiogenicMassesInOut.end(),
                  workspace.transportRollbackLowerRadiogenic.begin());
    }
    const auto rollbackOutputs = [&]() noexcept {
        std::copy(workspace.transportRollbackUpperEnthalpies.begin(), workspace.transportRollbackUpperEnthalpies.end(),
                  upperMantleEnthalpiesInOut.begin());
        std::copy(workspace.transportRollbackLowerEnthalpies.begin(), workspace.transportRollbackLowerEnthalpies.end(),
                  lowerMantleEnthalpiesInOut.begin());
        std::copy(workspace.transportRollbackUpperTemperatures.begin(),
                  workspace.transportRollbackUpperTemperatures.end(), upperMantleTemperaturesInOut.begin());
        std::copy(workspace.transportRollbackLowerTemperatures.begin(),
                  workspace.transportRollbackLowerTemperatures.end(), lowerMantleTemperaturesInOut.begin());
        if (transportRadiogenic) {
            std::copy(workspace.transportRollbackUpperRadiogenic.begin(),
                      workspace.transportRollbackUpperRadiogenic.end(), upperMantleRadiogenicMassesInOut.begin());
            std::copy(workspace.transportRollbackLowerRadiogenic.begin(),
                      workspace.transportRollbackLowerRadiogenic.end(), lowerMantleRadiogenicMassesInOut.begin());
        }
        return false;
    };

    if (convectionActive &&
        !applyConservativeMantleUpwindAdvection(grid, stepDeltaSeconds, upperMantleColumnMasses,
                                                lowerMantleColumnMassKilogramsPerSquareMeter,
                                                startConvectionPotentialsPascals, startDynamicViscositiesPascalSeconds,
                                                upperMantleEnthalpiesInOut, lowerMantleEnthalpiesInOut, workspace,
                                                upperMantleRadiogenicMassesInOut, lowerMantleRadiogenicMassesInOut)) {
        return rollbackOutputs();
    }

    if (!applyConservativeMantleMolecularLateralConduction(
            grid, stepDeltaSeconds, upperMantleColumnMasses, referenceUpperMantleColumnMassKilogramsPerSquareMeter,
            lowerMantleColumnMassKilogramsPerSquareMeter, upperMantleEnthalpiesInOut, lowerMantleEnthalpiesInOut,
            upperMantleTemperaturesInOut, lowerMantleTemperaturesInOut, workspace)) {
        return rollbackOutputs();
    }

    if (convectionActive && anyPositiveEddyDiffusion &&
        !applyConservativeMantleLateralDiffusion(grid, workspace.edgeDiffusionLengthSquaredMetersSquared,
                                                 upperMantleColumnMasses, upperMantleEnthalpiesInOut,
                                                 lowerMantleEnthalpiesInOut, workspace,
                                                 upperMantleRadiogenicMassesInOut, lowerMantleRadiogenicMassesInOut)) {
        return rollbackOutputs();
    }

    if (!applyConservativeMantleVerticalMixing(
            cellCount, configuration, stepDeltaSeconds, upperMantleColumnMasses,
            lowerMantleColumnMassKilogramsPerSquareMeter, startDynamicViscositiesPascalSeconds,
            upperMantleEnthalpiesInOut, lowerMantleEnthalpiesInOut, upperMantleTemperaturesInOut,
            lowerMantleTemperaturesInOut, upperMantleRadiogenicMassesInOut, lowerMantleRadiogenicMassesInOut)) {
        return rollbackOutputs();
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
