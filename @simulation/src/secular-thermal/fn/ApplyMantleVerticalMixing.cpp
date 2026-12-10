// 300 lines. Cohesive exact implicit backward-Euler two-layer vertical mantle mixing solver
// coupling Fourier conduction, supercritical Rayleigh-Benard exchange, and magma-ocean mixing.
#include "secular-thermal/fn/ApplyMantleVerticalMixing.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::secularThermal {

namespace {

[[nodiscard]] double evaluateMagmaCouplingSmoothstep(double meltFraction) noexcept {
    const double normalized = std::clamp(
        (meltFraction - magmaOceanCouplingLowerMeltFraction) /
            (magmaOceanCouplingUpperMeltFraction - magmaOceanCouplingLowerMeltFraction),
        0.0,
        1.0
    );
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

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

// Solves the exact implicit backward-Euler 2-reservoir exchange across arbitrary phase transitions:
//   transfer = conductance * stepDeltaSeconds * (T_lower(H_lower - transfer) - T_upper(H_upper + transfer))
// Strictly bracketed between 0 and equilibriumTransfer = f_u * H_l - f_l * H_u (exact 2nd law).
[[nodiscard]] double solveImplicitVerticalTransferJoulesPerSquareMeter(
    double upperEnthalpy,
    double lowerEnthalpy,
    double upperTemperature,
    double lowerTemperature,
    double conductanceTimesStep,
    double upperColumnMass,
    double lowerColumnMass,
    double upperSensibleCapacity,
    double lowerSensibleCapacity,
    double inverseUpperSensibleCapacity,
    double inverseLowerSensibleCapacity,
    double upperTotalLatentHeat,
    double lowerTotalLatentHeat,
    double upperSolidusEnthalpy,
    double upperLiquidusEnthalpy,
    double lowerSolidusEnthalpy,
    double lowerLiquidusEnthalpy
) noexcept {
    const double totalColumnMass = upperColumnMass + lowerColumnMass;
    const double upperMassFraction = upperColumnMass / totalColumnMass;
    const double lowerMassFraction = lowerColumnMass / totalColumnMass;
    const double equilibriumTransfer =
        upperMassFraction * lowerEnthalpy - lowerMassFraction * upperEnthalpy;
    if (equilibriumTransfer == 0.0 || conductanceTimesStep <= 0.0) {
        return 0.0;
    }
    if (!std::isfinite(conductanceTimesStep)) {
        return equilibriumTransfer;
    }

    // Closed-form exact fast path when both layers stay strictly on the same linear sensible branch.
    const bool bothSolid =
        upperTemperature <= mantleEffectiveSolidusTemperatureKelvin &&
        lowerTemperature <= mantleEffectiveSolidusTemperatureKelvin;
    const bool bothLiquid =
        upperTemperature >= mantleEffectiveLiquidusTemperatureKelvin &&
        lowerTemperature >= mantleEffectiveLiquidusTemperatureKelvin;
    if (bothSolid || bothLiquid) {
        const double inverseReducedCapacity = inverseUpperSensibleCapacity + inverseLowerSensibleCapacity;
        const double dimensionlessRate = conductanceTimesStep * inverseReducedCapacity;
        const double relaxationFraction = std::isfinite(dimensionlessRate)
            ? (dimensionlessRate / (1.0 + dimensionlessRate))
            : 1.0;
        return relaxationFraction * equilibriumTransfer;
    }

    // Safeguarded Newton-bisection on f(q) = q - K * (T_lower(H_lower - q) - T_upper(H_upper + q)) = 0.
    const double initialRate = conductanceTimesStep * (inverseUpperSensibleCapacity + inverseLowerSensibleCapacity);
    if (!std::isfinite(initialRate) || initialRate > 1.0e16) {
        return equilibriumTransfer;
    }
    double lowBound = std::min(0.0, equilibriumTransfer);
    double highBound = std::max(0.0, equilibriumTransfer);
    const double initialFraction = initialRate / (1.0 + initialRate);
    double estimate = std::clamp(initialFraction * equilibriumTransfer, lowBound, highBound);
    double warmUpper = upperTemperature;
    double warmLower = lowerTemperature;
    const double tolerance = 1.0e-12 * std::max(std::abs(equilibriumTransfer), 1.0);

    for (int iteration = 0; iteration < 32; ++iteration) {
        warmUpper = invertLayerTemperatureFastKelvin(
            upperEnthalpy + estimate, upperColumnMass,
            upperSolidusEnthalpy, upperLiquidusEnthalpy, upperTotalLatentHeat,
            inverseUpperSensibleCapacity, warmUpper);
        warmLower = invertLayerTemperatureFastKelvin(
            lowerEnthalpy - estimate, lowerColumnMass,
            lowerSolidusEnthalpy, lowerLiquidusEnthalpy, lowerTotalLatentHeat,
            inverseLowerSensibleCapacity, warmLower);
        const double residual = estimate - conductanceTimesStep * (warmLower - warmUpper);
        if (std::abs(residual) <= tolerance) {
            break;
        }
        if (residual < 0.0) {
            lowBound = estimate;
        } else {
            highBound = estimate;
        }
        if (highBound - lowBound <= tolerance) {
            estimate = 0.5 * (lowBound + highBound);
            break;
        }
        const double upperCapacity =
            (warmUpper <= mantleEffectiveSolidusTemperatureKelvin || warmUpper >= mantleEffectiveLiquidusTemperatureKelvin)
                ? upperSensibleCapacity
                : computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(warmUpper, upperColumnMass);
        const double lowerCapacity =
            (warmLower <= mantleEffectiveSolidusTemperatureKelvin || warmLower >= mantleEffectiveLiquidusTemperatureKelvin)
                ? lowerSensibleCapacity
                : computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(warmLower, lowerColumnMass);
        const double derivative = 1.0 + conductanceTimesStep * (1.0 / upperCapacity + 1.0 / lowerCapacity);
        const double newtonCandidate = estimate - residual / derivative;
        estimate = (newtonCandidate > lowBound && newtonCandidate < highBound)
            ? newtonCandidate
            : 0.5 * (lowBound + highBound);
    }
    return std::clamp(estimate, std::min(0.0, equilibriumTransfer), std::max(0.0, equilibriumTransfer));
}

} // namespace

bool applyConservativeMantleVerticalMixing(
    std::size_t cellCount,
    const SecularThermalConfiguration& configuration,
    double stepDeltaSeconds,
    double upperMantleColumnMassKilogramsPerSquareMeter,
    double lowerMantleColumnMassKilogramsPerSquareMeter,
    std::span<const double> startDynamicViscositiesPascalSeconds,
    std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut,
    std::span<double> upperMantleTemperaturesInOut,
    std::span<double> lowerMantleTemperaturesInOut
) noexcept {
    if (cellCount == 0U ||
        !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 ||
        !std::isfinite(upperMantleColumnMassKilogramsPerSquareMeter) || upperMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        !std::isfinite(lowerMantleColumnMassKilogramsPerSquareMeter) || lowerMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        startDynamicViscositiesPascalSeconds.size() != cellCount ||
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

    constexpr double conductiveVerticalConductance =
        mantleThermalConductivityWattsPerMeterKelvin / (0.5 * mantleTotalThicknessMeters);
    constexpr double upperInterfaceConductance =
        mantleThermalConductivityWattsPerMeterKelvin / upperMantleThicknessMeters;
    constexpr double rayleighGeometryOverDiffusivity =
        (upperMantleReferenceDensityKilogramsPerCubicMeter *
         mantleThermalExpansivityPerKelvin *
         upperMantleThicknessMeters * upperMantleThicknessMeters * upperMantleThicknessMeters) /
        mantleMolecularThermalDiffusivitySquareMetersPerSecond;
    constexpr double maximumRayleighNumber = 1.0e24;

    const double surfaceGravity = configuration.surfaceGravityMetersPerSecondSquared;
    const bool convectionActive = configuration.enableMantleConvection &&
        std::isfinite(surfaceGravity) && surfaceGravity > 0.0;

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

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double upperTemperature = invertLayerTemperatureFastKelvin(
            upperMantleEnthalpiesInOut[cellIndex],
            upperMantleColumnMassKilogramsPerSquareMeter,
            upperSolidusEnthalpy, upperLiquidusEnthalpy, upperTotalLatentHeat, inverseUpperSensibleCapacity,
            upperMantleTemperaturesInOut[cellIndex]
        );
        const double lowerTemperature = invertLayerTemperatureFastKelvin(
            lowerMantleEnthalpiesInOut[cellIndex],
            lowerMantleColumnMassKilogramsPerSquareMeter,
            lowerSolidusEnthalpy, lowerLiquidusEnthalpy, lowerTotalLatentHeat, inverseLowerSensibleCapacity,
            lowerMantleTemperaturesInOut[cellIndex]
        );

        double rayleighBenardConductance = 0.0;
        double magmaTurbulentConductance = 0.0;
        if (convectionActive) {
            const double meanMeltFraction = 0.5 * (
                computeMantleMeltFraction(upperTemperature) + computeMantleMeltFraction(lowerTemperature)
            );
            magmaTurbulentConductance = evaluateMagmaCouplingSmoothstep(meanMeltFraction) *
                magmaOceanVerticalMixingCoefficientWattsPerSquareMeterKelvin;

            const double verticalTemperatureJump = lowerTemperature - upperTemperature;
            const double localViscosity = startDynamicViscositiesPascalSeconds[cellIndex];
            if (verticalTemperatureJump > 0.0 && std::isfinite(localViscosity) && localViscosity > 0.0) {
                // Overflow-safe ordering: divide gravity by viscosity (~1e21) before multiplying by geometry factor.
                const double gravityPerViscosity = surfaceGravity / localViscosity;
                const double rawRayleighNumber =
                    (rayleighGeometryOverDiffusivity * gravityPerViscosity) * verticalTemperatureJump;
                const double localRayleighNumber = std::isfinite(rawRayleighNumber)
                    ? std::min(rawRayleighNumber, maximumRayleighNumber)
                    : maximumRayleighNumber;
                if (localRayleighNumber > criticalRayleighBenardNumber) {
                    const double supercriticalExcess =
                        (localRayleighNumber - criticalRayleighBenardNumber) / criticalRayleighBenardNumber;
                    const double excessCubeRoot = std::cbrt(supercriticalExcess);
                    const double nusseltExcess =
                        subgridVerticalNusseltPrefactor *
                        (supercriticalExcess / (1.0 + excessCubeRoot * excessCubeRoot));
                    rayleighBenardConductance = upperInterfaceConductance * nusseltExcess;
                }
            }
        }

        const double verticalConductance =
            conductiveVerticalConductance + rayleighBenardConductance + magmaTurbulentConductance;
        const double transferFromLowerToUpper = solveImplicitVerticalTransferJoulesPerSquareMeter(
            upperMantleEnthalpiesInOut[cellIndex],
            lowerMantleEnthalpiesInOut[cellIndex],
            upperTemperature,
            lowerTemperature,
            verticalConductance * stepDeltaSeconds,
            upperMantleColumnMassKilogramsPerSquareMeter,
            lowerMantleColumnMassKilogramsPerSquareMeter,
            upperSensibleCapacity,
            lowerSensibleCapacity,
            inverseUpperSensibleCapacity,
            inverseLowerSensibleCapacity,
            upperTotalLatentHeat,
            lowerTotalLatentHeat,
            upperSolidusEnthalpy,
            upperLiquidusEnthalpy,
            lowerSolidusEnthalpy,
            lowerLiquidusEnthalpy
        );

        upperMantleEnthalpiesInOut[cellIndex] += transferFromLowerToUpper;
        lowerMantleEnthalpiesInOut[cellIndex] -= transferFromLowerToUpper;

        upperMantleTemperaturesInOut[cellIndex] = invertLayerTemperatureFastKelvin(
            upperMantleEnthalpiesInOut[cellIndex],
            upperMantleColumnMassKilogramsPerSquareMeter,
            upperSolidusEnthalpy, upperLiquidusEnthalpy, upperTotalLatentHeat, inverseUpperSensibleCapacity,
            upperTemperature
        );
        lowerMantleTemperaturesInOut[cellIndex] = invertLayerTemperatureFastKelvin(
            lowerMantleEnthalpiesInOut[cellIndex],
            lowerMantleColumnMassKilogramsPerSquareMeter,
            lowerSolidusEnthalpy, lowerLiquidusEnthalpy, lowerTotalLatentHeat, inverseLowerSensibleCapacity,
            lowerTemperature
        );
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
