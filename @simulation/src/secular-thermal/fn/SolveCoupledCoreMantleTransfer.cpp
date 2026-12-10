// 284 lines. Cohesive implicit per-contact 2nd-law core-mantle thermal transfer solver using
// warm-started mantle enthalpy inversion and cubically convergent Halley cube-root refinement.
#include "secular-thermal/fn/SolveCoupledCoreMantleTransfer.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

namespace {

[[nodiscard]] inline double invertMantleTemperatureFastKelvin(
    double enthalpyJoulesPerSquareMeter,
    double mantleColumnMassKilogramsPerSquareMeter,
    double solidusEnthalpyJoulesPerSquareMeter,
    double liquidusEnthalpyJoulesPerSquareMeter,
    double totalLatentHeatJoulesPerSquareMeter,
    double inverseColumnSensibleCapacity,
    double warmGuessKelvin
) noexcept {
    if (enthalpyJoulesPerSquareMeter <= solidusEnthalpyJoulesPerSquareMeter) {
        return std::max(minimumPhysicalTemperatureKelvin, enthalpyJoulesPerSquareMeter * inverseColumnSensibleCapacity);
    }
    if (enthalpyJoulesPerSquareMeter >= liquidusEnthalpyJoulesPerSquareMeter) {
        return (enthalpyJoulesPerSquareMeter - totalLatentHeatJoulesPerSquareMeter) * inverseColumnSensibleCapacity;
    }
    return invertMantleTemperatureFromEnthalpyKelvin(
        enthalpyJoulesPerSquareMeter, mantleColumnMassKilogramsPerSquareMeter, warmGuessKelvin);
}

[[nodiscard]] inline double refineCubeRootExact(double value, double seed) noexcept {
    if (seed > 0.0) {
        const double seedCubed = seed * seed * seed;
        if (value > 0.5 * seedCubed && value < 2.0 * seedCubed) {
            double root = seed;
            for (int pass = 0; pass < 3; ++pass) {
                const double cubed = root * root * root;
                if (std::abs(cubed - value) <= 1.0e-15 * value) {
                    return root;
                }
                root *= (cubed + 2.0 * value) / (2.0 * cubed + value);
            }
            return root;
        }
    }
    return std::cbrt(value);
}

[[nodiscard]] double solveSingleCellImplicitCoreFluxWattsPerSquareMeter(
    double candidateCoreTemperatureKelvin,
    double equilibriumMantleEnthalpyJoulesPerSquareMeter,
    double preCoreMantleEnthalpyJoulesPerSquareMeter,
    double preCoreMantleTemperatureKelvin,
    double cellFluxPrefactor,
    double mantleColumnMassKilogramsPerSquareMeter,
    double solidusEnthalpyJoulesPerSquareMeter,
    double liquidusEnthalpyJoulesPerSquareMeter,
    double totalLatentHeatJoulesPerSquareMeter,
    double inverseColumnSensibleCapacity,
    double stepDeltaSeconds,
    double& cubeRootSeedInOut,
    double& sensitivityToCoreTemperatureOut
) noexcept {
    const double initialJump = candidateCoreTemperatureKelvin -
        preCoreMantleTemperatureKelvin * mantleAdiabaticBaseTemperatureRatio;
    if (initialJump <= 0.0 || cellFluxPrefactor <= 0.0 || stepDeltaSeconds <= 0.0) {
        sensitivityToCoreTemperatureOut = 0.0;
        return 0.0;
    }

    const double equilibriumFluxCap = std::max(
        0.0, (equilibriumMantleEnthalpyJoulesPerSquareMeter - preCoreMantleEnthalpyJoulesPerSquareMeter) / stepDeltaSeconds);
    if (equilibriumFluxCap <= 0.0) {
        sensitivityToCoreTemperatureOut = 0.0;
        return 0.0;
    }

    const double initialCubeRoot = refineCubeRootExact(initialJump, cubeRootSeedInOut);
    cubeRootSeedInOut = initialCubeRoot;
    const double zeroFluxEvaluation = cellFluxPrefactor * initialJump * initialCubeRoot;
    const double initialJumpDerivative = (4.0 / 3.0) * zeroFluxEvaluation / initialJump;
    const double initialEffectiveCapacity = computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
        preCoreMantleTemperatureKelvin, mantleColumnMassKilogramsPerSquareMeter);
    const double initialCouplingRate =
        mantleAdiabaticBaseTemperatureRatio * stepDeltaSeconds / std::max(initialEffectiveCapacity, 1.0);

    double lowFlux = 0.0;
    double highFlux = std::min(zeroFluxEvaluation, equilibriumFluxCap);
    double estimate = std::clamp(
        zeroFluxEvaluation / (1.0 + initialJumpDerivative * initialCouplingRate), lowFlux, highFlux);
    double lastJumpDerivative = initialJumpDerivative;
    double lastCouplingRate = initialCouplingRate;
    double localCubeRoot = initialCubeRoot;
    double warmTemperature = preCoreMantleTemperatureKelvin +
        estimate * stepDeltaSeconds / std::max(initialEffectiveCapacity, 1.0);
    const double tolerance = 1.0e-13 * std::max(zeroFluxEvaluation, 1.0e-18);

    for (int iteration = 0; iteration < 32; ++iteration) {
        const double postEnthalpy = preCoreMantleEnthalpyJoulesPerSquareMeter + estimate * stepDeltaSeconds;
        const double postMantleTemperature = invertMantleTemperatureFastKelvin(
            postEnthalpy, mantleColumnMassKilogramsPerSquareMeter,
            solidusEnthalpyJoulesPerSquareMeter, liquidusEnthalpyJoulesPerSquareMeter,
            totalLatentHeatJoulesPerSquareMeter, inverseColumnSensibleCapacity, warmTemperature);
        warmTemperature = postMantleTemperature;
        const double temperatureJump = candidateCoreTemperatureKelvin -
            postMantleTemperature * mantleAdiabaticBaseTemperatureRatio;
        double evaluatedFlux = 0.0;
        double jumpDerivative = 0.0;
        if (temperatureJump > 0.0) {
            localCubeRoot = refineCubeRootExact(temperatureJump, localCubeRoot);
            evaluatedFlux = cellFluxPrefactor * temperatureJump * localCubeRoot;
            jumpDerivative = (4.0 / 3.0) * evaluatedFlux / temperatureJump;
        }
        const double effectiveCapacity = computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
            postMantleTemperature, mantleColumnMassKilogramsPerSquareMeter);
        lastCouplingRate = mantleAdiabaticBaseTemperatureRatio * stepDeltaSeconds / std::max(effectiveCapacity, 1.0);
        lastJumpDerivative = jumpDerivative;
        const double residual = estimate - evaluatedFlux;
        if (std::abs(residual) <= tolerance) {
            break;
        }
        if (residual < 0.0) {
            lowFlux = estimate;
        } else {
            highFlux = estimate;
        }
        const double slope = 1.0 + jumpDerivative * lastCouplingRate;
        const double newtonCandidate = estimate - residual / slope;
        estimate = (newtonCandidate > lowFlux && newtonCandidate < highFlux)
            ? newtonCandidate
            : 0.5 * (lowFlux + highFlux);
        if (highFlux - lowFlux <= 1.0e-14 * std::max(highFlux, 1.0e-18)) {
            break;
        }
    }

    sensitivityToCoreTemperatureOut = lastJumpDerivative / (1.0 + lastJumpDerivative * lastCouplingRate);
    return estimate;
}

} // namespace

double solveCoupledCoreMantleTransferJoules(
    double initialCoreTemperatureKelvin,
    double initialCoreEnthalpyJoules,
    std::span<const double> preCoreMantleEnthalpiesJoulesPerSquareMeter,
    std::span<const double> cellMeltFractions,
    std::span<const double> cellAreasSquareMeters,
    double mantleColumnMassKilogramsPerSquareMeter,
    double coreToSurfaceAreaRatio,
    double stepDeltaSeconds,
    std::span<double> scratchPreCoreTemperaturesKelvin,
    std::span<double> coreFluxesOut
) noexcept {
    const std::size_t cellCount = coreFluxesOut.size();
    std::fill(coreFluxesOut.begin(), coreFluxesOut.end(), 0.0);
    if (cellCount == 0U ||
        preCoreMantleEnthalpiesJoulesPerSquareMeter.size() != cellCount ||
        cellMeltFractions.size() != cellCount ||
        cellAreasSquareMeters.size() != cellCount ||
        scratchPreCoreTemperaturesKelvin.size() != cellCount ||
        mantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        coreToSurfaceAreaRatio <= 0.0 ||
        stepDeltaSeconds <= 0.0) {
        return 0.0;
    }

    const double columnSensibleCapacity =
        mantleColumnMassKilogramsPerSquareMeter * mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double inverseColumnSensibleCapacity = 1.0 / columnSensibleCapacity;
    const double totalLatentHeat =
        mantleColumnMassKilogramsPerSquareMeter * mantleSilicateLatentHeatJoulesPerKilogram;
    const double solidusEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
        mantleEffectiveSolidusTemperatureKelvin, mantleColumnMassKilogramsPerSquareMeter);
    const double liquidusEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
        mantleEffectiveLiquidusTemperatureKelvin, mantleColumnMassKilogramsPerSquareMeter);
    const double baseFluxPrefactor =
        coreMantleBoundarySolidHeatTransferCoefficientWattsPerSquareMeterKelvin *
        coreToSurfaceAreaRatio /
        std::cbrt(coreMantleBoundaryReferenceTemperatureDifferenceKelvin);

    double minimumBaseTemperature = initialCoreTemperatureKelvin;
    double initialExplicitJoules = 0.0;
    double initialExplicitSlope = 0.0;
    double sharedCubeRootSeed = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double mantleTemperature = invertMantleTemperatureFastKelvin(
            preCoreMantleEnthalpiesJoulesPerSquareMeter[cellIndex], mantleColumnMassKilogramsPerSquareMeter,
            solidusEnthalpy, liquidusEnthalpy, totalLatentHeat, inverseColumnSensibleCapacity,
            scratchPreCoreTemperaturesKelvin[cellIndex]);
        scratchPreCoreTemperaturesKelvin[cellIndex] = mantleTemperature;
        const double baseTemperature = mantleTemperature * mantleAdiabaticBaseTemperatureRatio;
        const double initialJump = initialCoreTemperatureKelvin - baseTemperature;
        if (initialJump <= 0.0) {
            continue;
        }
        minimumBaseTemperature = std::min(minimumBaseTemperature, baseTemperature);
        sharedCubeRootSeed = refineCubeRootExact(initialJump, sharedCubeRootSeed);
        const double magmaBoost = 1.0 + (coreMantleBoundaryMagmaOceanTransferBoostFactor - 1.0) *
            std::clamp(cellMeltFractions[cellIndex], 0.0, 1.0);
        const double flux = (baseFluxPrefactor * magmaBoost) * initialJump * sharedCubeRootSeed;
        const double jumpDerivative = (4.0 / 3.0) * flux / initialJump;
        const double effectiveCapacity = computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
            mantleTemperature, mantleColumnMassKilogramsPerSquareMeter);
        const double couplingRate = mantleAdiabaticBaseTemperatureRatio * stepDeltaSeconds / std::max(effectiveCapacity, 1.0);
        const double damping = 1.0 / (1.0 + jumpDerivative * couplingRate);
        const double areaTimesStep = cellAreasSquareMeters[cellIndex] * stepDeltaSeconds;
        initialExplicitJoules += (flux * damping) * areaTimesStep;
        initialExplicitSlope += (jumpDerivative * damping) * areaTimesStep;
    }
    if (initialExplicitJoules <= 0.0) {
        return 0.0;
    }

    const auto evaluateTotalCoreExtraction = [&](double candidateCoreTemperature, double& derivativeOut) noexcept {
        const double equilibriumMantleEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
            candidateCoreTemperature / mantleAdiabaticBaseTemperatureRatio,
            mantleColumnMassKilogramsPerSquareMeter
        );
        double extractedJoules = 0.0;
        double extractedSlopeJoulesPerKelvin = 0.0;
        double runningCubeRootSeed = sharedCubeRootSeed;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double magmaBoost = 1.0 + (coreMantleBoundaryMagmaOceanTransferBoostFactor - 1.0) *
                std::clamp(cellMeltFractions[cellIndex], 0.0, 1.0);
            double cellSensitivity = 0.0;
            const double flux = solveSingleCellImplicitCoreFluxWattsPerSquareMeter(
                candidateCoreTemperature, equilibriumMantleEnthalpy,
                preCoreMantleEnthalpiesJoulesPerSquareMeter[cellIndex], scratchPreCoreTemperaturesKelvin[cellIndex],
                baseFluxPrefactor * magmaBoost, mantleColumnMassKilogramsPerSquareMeter,
                solidusEnthalpy, liquidusEnthalpy, totalLatentHeat, inverseColumnSensibleCapacity,
                stepDeltaSeconds, runningCubeRootSeed, cellSensitivity);
            coreFluxesOut[cellIndex] = flux;
            const double areaTimesStep = cellAreasSquareMeters[cellIndex] * stepDeltaSeconds;
            extractedJoules += flux * areaTimesStep;
            extractedSlopeJoulesPerKelvin += cellSensitivity * areaTimesStep;
        }
        derivativeOut = computeCoreEnthalpyDerivativeJoulesPerKelvin(candidateCoreTemperature) +
            extractedSlopeJoulesPerKelvin;
        return extractedJoules;
    };

    double lowTemperature = std::max(minimumPhysicalTemperatureKelvin, minimumBaseTemperature);
    double highTemperature = initialCoreTemperatureKelvin;
    const double initialDerivative =
        computeCoreEnthalpyDerivativeJoulesPerKelvin(initialCoreTemperatureKelvin) + initialExplicitSlope;
    double estimate = highTemperature - initialExplicitJoules / std::max(initialDerivative, 1.0);
    if (!(estimate > lowTemperature && estimate < highTemperature)) {
        estimate = 0.5 * (lowTemperature + highTemperature);
    }

    double derivative = 0.0;
    double extractedJoules = 0.0;
    for (int iteration = 0; iteration < 48; ++iteration) {
        extractedJoules = evaluateTotalCoreExtraction(estimate, derivative);
        const double residual = (computeCoreEnthalpyJoules(estimate) - initialCoreEnthalpyJoules) + extractedJoules;
        const double tolerance = 1.0e-13 * std::max({std::abs(initialCoreEnthalpyJoules), extractedJoules, 1.0});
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
