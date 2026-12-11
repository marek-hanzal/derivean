#include "secular-thermal/fn/SolveCoupledCoreMantleTransfer.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/SolveSingleCellCoreMantleFlux.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

double solveCoupledCoreMantleTransferJoules(
    double initialCoreTemperatureKelvin, double initialCoreEnthalpyJoules,
    std::span<const double> preCoreMantleEnthalpiesJoulesPerSquareMeter, std::span<const double> cellMeltFractions,
    std::span<const double> cellAreasSquareMeters, double mantleColumnMassKilogramsPerSquareMeter,
    double coreToSurfaceAreaRatio, double stepDeltaSeconds, std::span<double> scratchPreCoreTemperaturesKelvin,
    std::span<double> coreFluxesOut, double surfaceGravityMetersPerSecondSquared) noexcept {
    const std::size_t cellCount = coreFluxesOut.size();
    std::fill(coreFluxesOut.begin(), coreFluxesOut.end(), 0.0);
    if (cellCount == 0U || preCoreMantleEnthalpiesJoulesPerSquareMeter.size() != cellCount ||
        cellMeltFractions.size() != cellCount || cellAreasSquareMeters.size() != cellCount ||
        scratchPreCoreTemperaturesKelvin.size() != cellCount || !std::isfinite(initialCoreTemperatureKelvin) ||
        !std::isfinite(initialCoreEnthalpyJoules) || !std::isfinite(mantleColumnMassKilogramsPerSquareMeter) ||
        mantleColumnMassKilogramsPerSquareMeter <= 0.0 || !std::isfinite(coreToSurfaceAreaRatio) ||
        coreToSurfaceAreaRatio <= 0.0 || !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared < 0.0) {
        return 0.0;
    }

    const auto lowerLayer = buildMantleLayerThermalParameters(mantleColumnMassKilogramsPerSquareMeter);
    const double adiabaticBaseRatio = computeMantleAdiabaticBaseTemperatureRatio(surfaceGravityMetersPerSecondSquared);
    if (!std::isfinite(adiabaticBaseRatio)) {
        return 0.0;
    }
    const double gravityRatio = surfaceGravityMetersPerSecondSquared / gravity::standardGravityMetersPerSecondSquared;
    const double convectiveGravityScale =
        gravityRatio > 0.0 ? (gravityRatio == 1.0 ? 1.0 : std::cbrt(gravityRatio)) : 0.0;
    const double conductiveSurfaceConductance =
        coreMantleBoundaryConductiveTransferCoefficientWattsPerSquareMeterKelvin * coreToSurfaceAreaRatio;
    const double baseConvectiveSurfacePrefactor =
        coreMantleBoundaryConvectiveTransferCoefficientWattsPerSquareMeterKelvin * coreToSurfaceAreaRatio *
        convectiveGravityScale / std::cbrt(coreMantleBoundaryReferenceTemperatureDifferenceKelvin);

    double minimumBaseTemperature = initialCoreTemperatureKelvin;
    double maximumBaseTemperature = initialCoreTemperatureKelvin;
    double maximumAbsoluteInitialJump = 0.0;
    double initialExplicitJoules = 0.0;
    double initialExplicitSlope = 0.0;
    double sharedCubeRootSeed = 0.0;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double mantleTemperature =
            invertMantleLayerTemperatureFastKelvin(preCoreMantleEnthalpiesJoulesPerSquareMeter[cellIndex], lowerLayer,
                                                   scratchPreCoreTemperaturesKelvin[cellIndex]);
        scratchPreCoreTemperaturesKelvin[cellIndex] = mantleTemperature;
        const double baseTemperature = mantleTemperature * adiabaticBaseRatio;
        minimumBaseTemperature = std::min(minimumBaseTemperature, baseTemperature);
        maximumBaseTemperature = std::max(maximumBaseTemperature, baseTemperature);

        const double initialJump = initialCoreTemperatureKelvin - baseTemperature;
        maximumAbsoluteInitialJump = std::max(maximumAbsoluteInitialJump, std::abs(initialJump));
        if (initialJump == 0.0) {
            continue;
        }

        const double convectivePrefactor =
            baseConvectiveSurfacePrefactor * computeCoreMantleBoundaryMagmaBoost(cellMeltFractions[cellIndex]);
        double jumpDerivative = 0.0;
        const double flux = evaluateCoreMantleBoundarySurfaceFluxAndDerivative(
            initialJump, conductiveSurfaceConductance, convectivePrefactor, sharedCubeRootSeed, jumpDerivative);
        const double effectiveCapacity = std::max(computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
                                                      mantleTemperature, mantleColumnMassKilogramsPerSquareMeter),
                                                  1.0);
        const double damping = 1.0 / (1.0 + jumpDerivative * adiabaticBaseRatio * stepDeltaSeconds / effectiveCapacity);
        const double areaTimesStep = cellAreasSquareMeters[cellIndex] * stepDeltaSeconds;
        initialExplicitJoules += (flux * damping) * areaTimesStep;
        initialExplicitSlope += (jumpDerivative * damping) * areaTimesStep;
    }
    if (maximumAbsoluteInitialJump <= 0.0) {
        return 0.0;
    }

    const auto evaluateTotalCoreExtraction = [&](double candidateCoreTemperature, double& derivativeOut) noexcept {
        const double equilibriumMantleEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
            candidateCoreTemperature / adiabaticBaseRatio, mantleColumnMassKilogramsPerSquareMeter);
        double extractedJoules = 0.0;
        double extractedSlope = 0.0;
        double runningCubeRootSeed = sharedCubeRootSeed;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double convectivePrefactor =
                baseConvectiveSurfacePrefactor * computeCoreMantleBoundaryMagmaBoost(cellMeltFractions[cellIndex]);
            double cellSensitivity = 0.0;
            const double flux = solveSingleCellImplicitCoreFluxWattsPerSquareMeter(
                candidateCoreTemperature, equilibriumMantleEnthalpy,
                preCoreMantleEnthalpiesJoulesPerSquareMeter[cellIndex], scratchPreCoreTemperaturesKelvin[cellIndex],
                conductiveSurfaceConductance, convectivePrefactor, adiabaticBaseRatio, lowerLayer, stepDeltaSeconds,
                runningCubeRootSeed, cellSensitivity);
            coreFluxesOut[cellIndex] = flux;
            const double areaTimesStep = cellAreasSquareMeters[cellIndex] * stepDeltaSeconds;
            extractedJoules += flux * areaTimesStep;
            extractedSlope += cellSensitivity * areaTimesStep;
        }
        derivativeOut = computeCoreEnthalpyDerivativeJoulesPerKelvin(candidateCoreTemperature) + extractedSlope;
        return extractedJoules;
    };

    double lowTemperature = std::max(minimumPhysicalTemperatureKelvin, minimumBaseTemperature);
    double highTemperature = std::max(minimumPhysicalTemperatureKelvin, maximumBaseTemperature);
    if (highTemperature <= lowTemperature) {
        return 0.0;
    }

    const double initialDerivative =
        computeCoreEnthalpyDerivativeJoulesPerKelvin(initialCoreTemperatureKelvin) + initialExplicitSlope;
    double estimate = initialCoreTemperatureKelvin - initialExplicitJoules / std::max(initialDerivative, 1.0);
    if (!(estimate > lowTemperature && estimate < highTemperature)) {
        estimate = 0.5 * (lowTemperature + highTemperature);
    }

    double derivative = 0.0;
    double extractedJoules = 0.0;
    for (int iteration = 0; iteration < 48; ++iteration) {
        extractedJoules = evaluateTotalCoreExtraction(estimate, derivative);
        const double residual = (computeCoreEnthalpyJoules(estimate) - initialCoreEnthalpyJoules) + extractedJoules;
        const double tolerance =
            1.0e-13 * std::max({std::abs(initialCoreEnthalpyJoules), std::abs(extractedJoules), 1.0});
        if (std::abs(residual) <= tolerance) {
            break;
        }
        if (residual < 0.0) {
            lowTemperature = estimate;
        } else {
            highTemperature = estimate;
        }
        const double newtonCandidate = estimate - residual / std::max(derivative, 1.0);
        estimate = (newtonCandidate > lowTemperature && newtonCandidate < highTemperature)
                       ? newtonCandidate
                       : 0.5 * (lowTemperature + highTemperature);
        if (highTemperature - lowTemperature <= 1.0e-13 * std::max(highTemperature, 1.0)) {
            extractedJoules = evaluateTotalCoreExtraction(estimate, derivative);
            break;
        }
    }
    return extractedJoules;
}

} // namespace derivean::simulation::secularThermal
