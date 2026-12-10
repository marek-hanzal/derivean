// 368 lines. Cohesive conservative lateral mantle heat transport combining exact Fourier
// molecular temperature conduction (mush-safe k = 4 W/(m*K)) and Prandtl eddy enthalpy diffusion.
#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

namespace {

[[nodiscard]] inline double invertLayerTemperatureFastKelvin(
    double enthalpyJoulesPerSquareMeter,
    double columnMassKilogramsPerSquareMeter,
    double solidusEnthalpy,
    double liquidusEnthalpy,
    double totalLatentHeat,
    double inverseSensibleCapacity,
    double warmGuessKelvin
) noexcept {
    if (enthalpyJoulesPerSquareMeter <= solidusEnthalpy) {
        return std::max(minimumPhysicalTemperatureKelvin, enthalpyJoulesPerSquareMeter * inverseSensibleCapacity);
    }
    if (enthalpyJoulesPerSquareMeter >= liquidusEnthalpy) {
        return (enthalpyJoulesPerSquareMeter - totalLatentHeat) * inverseSensibleCapacity;
    }
    return invertMantleTemperatureFromEnthalpyKelvin(
        enthalpyJoulesPerSquareMeter, columnMassKilogramsPerSquareMeter, warmGuessKelvin);
}

// Exact conservative slack-proportional projection onto [globalMinimumEnthalpy, globalMaximumEnthalpy].
// Eliminates O(1e-12) CG stopping-tolerance undershoots on far-field zero cells without blocking
// multi-hop implicit transport or breaking exact area-weighted enthalpy conservation.
void projectEnthalpyFieldOntoPhysicalBounds(
    const sphere::VoronoiSphereGrid& grid,
    double globalMinimumEnthalpy,
    double globalMaximumEnthalpy,
    std::span<double> layerEnthalpiesInOut
) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    double residualEnergyJoules = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double rawValue = layerEnthalpiesInOut[cellIndex];
        const double clampedValue = std::clamp(rawValue, globalMinimumEnthalpy, globalMaximumEnthalpy);
        if (clampedValue != rawValue) {
            residualEnergyJoules += (rawValue - clampedValue) * grid.cellAreasSquareMeters[cellIndex];
            layerEnthalpiesInOut[cellIndex] = clampedValue;
        }
    }

    if (residualEnergyJoules < 0.0) {
        double totalLowerSlackJoules = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            totalLowerSlackJoules +=
                (layerEnthalpiesInOut[cellIndex] - globalMinimumEnthalpy) * grid.cellAreasSquareMeters[cellIndex];
        }
        if (totalLowerSlackJoules > 0.0) {
            const double reductionFraction = std::clamp((-residualEnergyJoules) / totalLowerSlackJoules, 0.0, 1.0);
            for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double slack = layerEnthalpiesInOut[cellIndex] - globalMinimumEnthalpy;
                layerEnthalpiesInOut[cellIndex] = std::max(
                    globalMinimumEnthalpy, layerEnthalpiesInOut[cellIndex] - reductionFraction * slack);
            }
        }
    } else if (residualEnergyJoules > 0.0) {
        double totalUpperSlackJoules = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            totalUpperSlackJoules +=
                (globalMaximumEnthalpy - layerEnthalpiesInOut[cellIndex]) * grid.cellAreasSquareMeters[cellIndex];
        }
        if (totalUpperSlackJoules > 0.0) {
            const double additionFraction = std::clamp(residualEnergyJoules / totalUpperSlackJoules, 0.0, 1.0);
            for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double slack = globalMaximumEnthalpy - layerEnthalpiesInOut[cellIndex];
                layerEnthalpiesInOut[cellIndex] = std::min(
                    globalMaximumEnthalpy, layerEnthalpiesInOut[cellIndex] + additionFraction * slack);
            }
        }
    }
}

[[nodiscard]] bool solveImplicitLateralEnthalpyDiffusionIntoBuffer(
    const sphere::VoronoiSphereGrid& grid,
    double diffusionLengthSquaredMetersSquared,
    double fourierNumber,
    std::span<const double> inputEnthalpies,
    std::span<double> outputEnthalpies,
    MantleConvectionWorkspace& workspace
) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || diffusionLengthSquaredMetersSquared <= 0.0) {
        std::copy(inputEnthalpies.begin(), inputEnthalpies.end(), outputEnthalpies.begin());
        return true;
    }

    double globalMinimumEnthalpy = inputEnthalpies[0U];
    double globalMaximumEnthalpy = globalMinimumEnthalpy;
    double weightedMeanEnthalpy = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double value = inputEnthalpies[cellIndex];
        if (!std::isfinite(value)) {
            return false;
        }
        globalMinimumEnthalpy = std::min(globalMinimumEnthalpy, value);
        globalMaximumEnthalpy = std::max(globalMaximumEnthalpy, value);
        weightedMeanEnthalpy += value * grid.cellAreasSquareMeters[cellIndex];
    }
    weightedMeanEnthalpy /= grid.totalSurfaceAreaSquareMeters;

    if (globalMaximumEnthalpy <= globalMinimumEnthalpy) {
        std::copy(inputEnthalpies.begin(), inputEnthalpies.end(), outputEnthalpies.begin());
        return true;
    }

    // For extreme diffusion lengths exceeding floating-point stiffness, exact steady-state limit is global mean.
    if (!std::isfinite(fourierNumber) || fourierNumber > 1.0e10) {
        std::fill(outputEnthalpies.begin(), outputEnthalpies.end(), weightedMeanEnthalpy);
        return true;
    }

    // Solve M-matrix backward-Euler system (A - L^2 * Laplacian) * phi = A * (H - mean) in zero-mean space;
    // initialize at 0.0 when Fo > 1 so initial residual stays O(1).
    const double initialGuessScale = fourierNumber > 1.0 ? 0.0 : 1.0;
    double rightHandSideNormSquared = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double anomaly = inputEnthalpies[cellIndex] - weightedMeanEnthalpy;
        const double weightedAnomaly = grid.cellAreasSquareMeters[cellIndex] * anomaly;
        workspace.helmholtzRightHandSide[cellIndex] = weightedAnomaly;
        workspace.helmholtzSolution[cellIndex] = initialGuessScale * anomaly;
        rightHandSideNormSquared += weightedAnomaly * weightedAnomaly;
    }
    if (rightHandSideNormSquared <= 0.0) {
        std::copy(inputEnthalpies.begin(), inputEnthalpies.end(), outputEnthalpies.begin());
        return true;
    }

    const bool converged = solveScreenedSphericalHelmholtz(
        grid,
        workspace,
        diffusionLengthSquaredMetersSquared,
        mantleImplicitDiffusionRelativeTolerance,
        mantleImplicitDiffusionMaximumIterations,
        workspace.helmholtzRightHandSide,
        rightHandSideNormSquared,
        workspace.helmholtzSolution
    );
    if (!converged) {
        return false;
    }

    // Reconstruct exact conservative edge fluxes from the converged backward-Euler solution.
    std::fill(workspace.upperEnergyDeltasJoules.begin(), workspace.upperEnergyDeltasJoules.end(), 0.0);
    for (const auto& edge : workspace.compactEdges) {
        const double fluxJoules = diffusionLengthSquaredMetersSquared * edge.edgeGeometryRatio *
            (workspace.helmholtzSolution[edge.firstCellIndex] - workspace.helmholtzSolution[edge.secondCellIndex]);
        workspace.upperEnergyDeltasJoules[edge.firstCellIndex] -= fluxJoules;
        workspace.upperEnergyDeltasJoules[edge.secondCellIndex] += fluxJoules;
    }

    bool requiresBoundProjection = false;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double updatedValue = inputEnthalpies[cellIndex] +
            workspace.upperEnergyDeltasJoules[cellIndex] * grid.cellInverseAreasPerSquareMeter[cellIndex];
        if (!std::isfinite(updatedValue)) {
            return false;
        }
        outputEnthalpies[cellIndex] = updatedValue;
        if (updatedValue < globalMinimumEnthalpy || updatedValue > globalMaximumEnthalpy) {
            requiresBoundProjection = true;
        }
    }

    if (requiresBoundProjection) {
        projectEnthalpyFieldOntoPhysicalBounds(
            grid, globalMinimumEnthalpy, globalMaximumEnthalpy, outputEnthalpies);
    }
    return true;
}

} // namespace

bool applyConservativeMantleMolecularLateralConduction(
    const sphere::VoronoiSphereGrid& grid,
    double stepDeltaSeconds,
    double upperMantleColumnMassKilogramsPerSquareMeter,
    double lowerMantleColumnMassKilogramsPerSquareMeter,
    std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut,
    std::span<double> upperMantleTemperaturesInOut,
    std::span<double> lowerMantleTemperaturesInOut,
    MantleConvectionWorkspace& workspace
) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || grid.totalSurfaceAreaSquareMeters <= 0.0 ||
        workspace.preparedGridPointer != &grid ||
        !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds < 0.0 ||
        !std::isfinite(upperMantleColumnMassKilogramsPerSquareMeter) || upperMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        !std::isfinite(lowerMantleColumnMassKilogramsPerSquareMeter) || lowerMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        upperMantleEnthalpiesInOut.size() != cellCount ||
        lowerMantleEnthalpiesInOut.size() != cellCount ||
        upperMantleTemperaturesInOut.size() != cellCount ||
        lowerMantleTemperaturesInOut.size() != cellCount) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(upperMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(upperMantleTemperaturesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleTemperaturesInOut[cellIndex])) {
            return false;
        }
    }
    if (stepDeltaSeconds == 0.0) {
        return true;
    }

    const double molecularLengthSquared = mantleMolecularThermalDiffusivitySquareMetersPerSecond * stepDeltaSeconds;
    const double molecularFourierNumber =
        molecularLengthSquared * workspace.maximumDiffusionGeometryFactorPerSquareMeter;
    const double requiredSubcycles = molecularFourierNumber > 0.0
        ? (molecularFourierNumber / mantleConvectionMaximumCourantNumber)
        : 0.0;
    if (!std::isfinite(requiredSubcycles) ||
        requiredSubcycles > static_cast<double>(mantleMaximumAdvectionSubcycles)) {
        return false;
    }
    const std::size_t subcycleCount = requiredSubcycles > 0.0
        ? std::max<std::size_t>(1U, static_cast<std::size_t>(std::ceil(requiredSubcycles)))
        : 1U;
    const double subcycleLengthSquared = molecularLengthSquared / static_cast<double>(subcycleCount);

    const double upperSensibleCapacity =
        upperMantleColumnMassKilogramsPerSquareMeter * mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double lowerSensibleCapacity =
        lowerMantleColumnMassKilogramsPerSquareMeter * mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double inverseUpperSensibleCapacity = 1.0 / upperSensibleCapacity;
    const double inverseLowerSensibleCapacity = 1.0 / lowerSensibleCapacity;
    const double upperTotalLatentHeat =
        upperMantleColumnMassKilogramsPerSquareMeter * mantleSilicateLatentHeatJoulesPerKilogram;
    const double lowerTotalLatentHeat =
        lowerMantleColumnMassKilogramsPerSquareMeter * mantleSilicateLatentHeatJoulesPerKilogram;
    const double upperSolidusEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
        mantleEffectiveSolidusTemperatureKelvin, upperMantleColumnMassKilogramsPerSquareMeter);
    const double upperLiquidusEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
        mantleEffectiveLiquidusTemperatureKelvin, upperMantleColumnMassKilogramsPerSquareMeter);
    const double lowerSolidusEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
        mantleEffectiveSolidusTemperatureKelvin, lowerMantleColumnMassKilogramsPerSquareMeter);
    const double lowerLiquidusEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
        mantleEffectiveLiquidusTemperatureKelvin, lowerMantleColumnMassKilogramsPerSquareMeter);

    // Effective lateral Fourier conductance: k_m * H_layer = kappa_mol * (m_layer * c_p).
    const double upperConductanceTimesStep = subcycleLengthSquared * upperSensibleCapacity;
    const double lowerConductanceTimesStep = subcycleLengthSquared * lowerSensibleCapacity;

    for (std::size_t subcycle = 0U; subcycle < subcycleCount; ++subcycle) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            upperMantleTemperaturesInOut[cellIndex] = invertLayerTemperatureFastKelvin(
                upperMantleEnthalpiesInOut[cellIndex], upperMantleColumnMassKilogramsPerSquareMeter,
                upperSolidusEnthalpy, upperLiquidusEnthalpy, upperTotalLatentHeat, inverseUpperSensibleCapacity,
                upperMantleTemperaturesInOut[cellIndex]);
            lowerMantleTemperaturesInOut[cellIndex] = invertLayerTemperatureFastKelvin(
                lowerMantleEnthalpiesInOut[cellIndex], lowerMantleColumnMassKilogramsPerSquareMeter,
                lowerSolidusEnthalpy, lowerLiquidusEnthalpy, lowerTotalLatentHeat, inverseLowerSensibleCapacity,
                lowerMantleTemperaturesInOut[cellIndex]);
            workspace.upperEnergyDeltasJoules[cellIndex] = 0.0;
            workspace.lowerEnergyDeltasJoules[cellIndex] = 0.0;
        }
        for (const auto& edge : workspace.compactEdges) {
            const double upperFlux = upperConductanceTimesStep * edge.edgeGeometryRatio *
                (upperMantleTemperaturesInOut[edge.firstCellIndex] - upperMantleTemperaturesInOut[edge.secondCellIndex]);
            const double lowerFlux = lowerConductanceTimesStep * edge.edgeGeometryRatio *
                (lowerMantleTemperaturesInOut[edge.firstCellIndex] - lowerMantleTemperaturesInOut[edge.secondCellIndex]);
            workspace.upperEnergyDeltasJoules[edge.firstCellIndex] -= upperFlux;
            workspace.upperEnergyDeltasJoules[edge.secondCellIndex] += upperFlux;
            workspace.lowerEnergyDeltasJoules[edge.firstCellIndex] -= lowerFlux;
            workspace.lowerEnergyDeltasJoules[edge.secondCellIndex] += lowerFlux;
        }
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
            upperMantleEnthalpiesInOut[cellIndex] += workspace.upperEnergyDeltasJoules[cellIndex] * inverseArea;
            lowerMantleEnthalpiesInOut[cellIndex] += workspace.lowerEnergyDeltasJoules[cellIndex] * inverseArea;
        }
    }
    return true;
}

bool applyConservativeMantleLateralDiffusion(
    const sphere::VoronoiSphereGrid& grid,
    double diffusionLengthSquaredMetersSquared,
    std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut,
    MantleConvectionWorkspace& workspace
) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || grid.totalSurfaceAreaSquareMeters <= 0.0 ||
        upperMantleEnthalpiesInOut.size() != cellCount ||
        lowerMantleEnthalpiesInOut.size() != cellCount ||
        workspace.preparedGridPointer != &grid ||
        !std::isfinite(diffusionLengthSquaredMetersSquared) ||
        diffusionLengthSquaredMetersSquared < 0.0) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(upperMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleEnthalpiesInOut[cellIndex])) {
            return false;
        }
    }
    if (diffusionLengthSquaredMetersSquared == 0.0) {
        return true;
    }

    const double fourierNumber =
        diffusionLengthSquaredMetersSquared * workspace.maximumDiffusionGeometryFactorPerSquareMeter;
    constexpr double maximumExplicitFourierNumber = 6.0 * mantleConvectionMaximumCourantNumber;
    if (!std::isfinite(fourierNumber) || fourierNumber > maximumExplicitFourierNumber) {
        // Solve both layers into scratch buffers first so a failure on the lower layer never mutates the upper layer.
        if (!solveImplicitLateralEnthalpyDiffusionIntoBuffer(
                grid, diffusionLengthSquaredMetersSquared, fourierNumber,
                upperMantleEnthalpiesInOut, workspace.upperSpecificEnthalpies, workspace) ||
            !solveImplicitLateralEnthalpyDiffusionIntoBuffer(
                grid, diffusionLengthSquaredMetersSquared, fourierNumber,
                lowerMantleEnthalpiesInOut, workspace.lowerSpecificEnthalpies, workspace)) {
            return false;
        }
        std::copy(workspace.upperSpecificEnthalpies.begin(), workspace.upperSpecificEnthalpies.end(),
            upperMantleEnthalpiesInOut.begin());
        std::copy(workspace.lowerSpecificEnthalpies.begin(), workspace.lowerSpecificEnthalpies.end(),
            lowerMantleEnthalpiesInOut.begin());
        return true;
    }

    const std::size_t explicitSubcycles = fourierNumber > 0.0
        ? std::max<std::size_t>(
              1U,
              static_cast<std::size_t>(std::ceil(fourierNumber / mantleConvectionMaximumCourantNumber))
          )
        : 1U;
    const double subcycleLengthSquared = diffusionLengthSquaredMetersSquared / static_cast<double>(explicitSubcycles);
    for (std::size_t subcycle = 0U; subcycle < explicitSubcycles; ++subcycle) {
        std::fill(workspace.upperEnergyDeltasJoules.begin(), workspace.upperEnergyDeltasJoules.end(), 0.0);
        std::fill(workspace.lowerEnergyDeltasJoules.begin(), workspace.lowerEnergyDeltasJoules.end(), 0.0);
        for (const auto& edge : workspace.compactEdges) {
            const double transferFactor = subcycleLengthSquared * edge.edgeGeometryRatio;
            const double upperFlux = transferFactor *
                (upperMantleEnthalpiesInOut[edge.firstCellIndex] - upperMantleEnthalpiesInOut[edge.secondCellIndex]);
            const double lowerFlux = transferFactor *
                (lowerMantleEnthalpiesInOut[edge.firstCellIndex] - lowerMantleEnthalpiesInOut[edge.secondCellIndex]);
            workspace.upperEnergyDeltasJoules[edge.firstCellIndex] -= upperFlux;
            workspace.upperEnergyDeltasJoules[edge.secondCellIndex] += upperFlux;
            workspace.lowerEnergyDeltasJoules[edge.firstCellIndex] -= lowerFlux;
            workspace.lowerEnergyDeltasJoules[edge.secondCellIndex] += lowerFlux;
        }
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
            upperMantleEnthalpiesInOut[cellIndex] += workspace.upperEnergyDeltasJoules[cellIndex] * inverseArea;
            lowerMantleEnthalpiesInOut[cellIndex] += workspace.lowerEnergyDeltasJoules[cellIndex] * inverseArea;
        }
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
