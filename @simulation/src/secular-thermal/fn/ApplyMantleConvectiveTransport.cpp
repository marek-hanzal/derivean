#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"
#include "secular-thermal/fn/ApplyMantleMolecularLateralConduction.hpp"
#include "secular-thermal/fn/ApplyMantleUpwindAdvection.hpp"
#include "secular-thermal/fn/ApplyMantleVerticalMixing.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"

#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::simulation::secularThermal {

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
    double rootMeanSquareMantleSpeedMetersPerSecond, double upperMantleColumnMassKilogramsPerSquareMeter,
    double lowerMantleColumnMassKilogramsPerSquareMeter, std::span<const double> startConvectionPotentialsPascals,
    std::span<const double> startDynamicViscositiesPascalSeconds, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, std::span<double> upperMantleTemperaturesInOut,
    std::span<double> lowerMantleTemperaturesInOut, MantleConvectionWorkspace& workspace) {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 ||
        !std::isfinite(rootMeanSquareMantleSpeedMetersPerSecond) || rootMeanSquareMantleSpeedMetersPerSecond < 0.0 ||
        !std::isfinite(upperMantleColumnMassKilogramsPerSquareMeter) ||
        upperMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        !std::isfinite(lowerMantleColumnMassKilogramsPerSquareMeter) ||
        lowerMantleColumnMassKilogramsPerSquareMeter <= 0.0 || startConvectionPotentialsPascals.size() != cellCount ||
        startDynamicViscositiesPascalSeconds.size() != cellCount || upperMantleEnthalpiesInOut.size() != cellCount ||
        lowerMantleEnthalpiesInOut.size() != cellCount || upperMantleTemperaturesInOut.size() != cellCount ||
        lowerMantleTemperaturesInOut.size() != cellCount) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(startConvectionPotentialsPascals[cellIndex]) ||
            !std::isfinite(startDynamicViscositiesPascalSeconds[cellIndex]) ||
            !std::isfinite(upperMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(upperMantleTemperaturesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleTemperaturesInOut[cellIndex])) {
            return false;
        }
    }

    prepareMantleConvectionWorkspace(grid, workspace);
    const bool convectionActive = configuration.enableMantleConvection &&
                                  std::isfinite(configuration.surfaceGravityMetersPerSecondSquared) &&
                                  configuration.surfaceGravityMetersPerSecondSquared > 0.0;

    if (convectionActive &&
        !applyConservativeMantleUpwindAdvection(grid, stepDeltaSeconds, upperMantleColumnMassKilogramsPerSquareMeter,
                                                lowerMantleColumnMassKilogramsPerSquareMeter,
                                                startConvectionPotentialsPascals, startDynamicViscositiesPascalSeconds,
                                                upperMantleEnthalpiesInOut, lowerMantleEnthalpiesInOut, workspace)) {
        return false;
    }

    if (!applyConservativeMantleMolecularLateralConduction(
            grid, stepDeltaSeconds, upperMantleColumnMassKilogramsPerSquareMeter,
            lowerMantleColumnMassKilogramsPerSquareMeter, upperMantleEnthalpiesInOut, lowerMantleEnthalpiesInOut,
            upperMantleTemperaturesInOut, lowerMantleTemperaturesInOut, workspace)) {
        return false;
    }

    const double eddyDiffusivity = computeMantleEddyLateralDiffusivitySquareMetersPerSecond(
        rootMeanSquareMantleSpeedMetersPerSecond, configuration.enableMantleConvection,
        configuration.surfaceGravityMetersPerSecondSquared);
    if (eddyDiffusivity > 0.0 &&
        !applyConservativeMantleLateralDiffusion(grid, eddyDiffusivity * stepDeltaSeconds, upperMantleEnthalpiesInOut,
                                                 lowerMantleEnthalpiesInOut, workspace)) {
        return false;
    }

    return applyConservativeMantleVerticalMixing(
        cellCount, configuration, stepDeltaSeconds, upperMantleColumnMassKilogramsPerSquareMeter,
        lowerMantleColumnMassKilogramsPerSquareMeter, startDynamicViscositiesPascalSeconds, upperMantleEnthalpiesInOut,
        lowerMantleEnthalpiesInOut, upperMantleTemperaturesInOut, lowerMantleTemperaturesInOut);
}

} // namespace derivean::simulation::secularThermal
