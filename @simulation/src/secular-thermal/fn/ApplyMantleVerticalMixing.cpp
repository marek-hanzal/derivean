#include "secular-thermal/fn/ApplyMantleVerticalMixing.hpp"

#include "gravity/constant/StandardGravity.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/ValidateDualLayerMantleFields.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::secularThermal {

namespace {

// Solves the exact implicit backward-Euler 2-reservoir exchange across arbitrary phase transitions:
//   transfer = conductance * stepDeltaSeconds * (T_lower(H_lower - transfer) - T_upper(H_upper + transfer))
// Strictly bracketed between 0 and equilibriumTransfer derived from the passed layer masses (exact 2nd law).
[[nodiscard]] double solveImplicitVerticalTransferJoulesPerSquareMeter(
    double upperEnthalpy, double lowerEnthalpy, double upperTemperature, double lowerTemperature,
    double conductanceTimesStep, const MantleLayerThermalParameters& upperLayer,
    const MantleLayerThermalParameters& lowerLayer) noexcept {
    const double totalColumnMass =
        upperLayer.columnMassKilogramsPerSquareMeter + lowerLayer.columnMassKilogramsPerSquareMeter;
    const double upperMassFraction = upperLayer.columnMassKilogramsPerSquareMeter / totalColumnMass;
    const double lowerMassFraction = lowerLayer.columnMassKilogramsPerSquareMeter / totalColumnMass;
    const double equilibriumTransfer = upperMassFraction * lowerEnthalpy - lowerMassFraction * upperEnthalpy;
    if (equilibriumTransfer == 0.0 || conductanceTimesStep <= 0.0) {
        return 0.0;
    }
    if (!std::isfinite(conductanceTimesStep)) {
        return equilibriumTransfer;
    }

    const double inverseReducedSensibleCapacity = upperLayer.inverseSensibleHeatCapacitySquareMeterKelvinPerJoule +
                                                  lowerLayer.inverseSensibleHeatCapacitySquareMeterKelvinPerJoule;
    const double sensibleRate = conductanceTimesStep * inverseReducedSensibleCapacity;
    if (!std::isfinite(sensibleRate) || sensibleRate > 1.0e16) {
        return equilibriumTransfer;
    }

    // Closed-form exact fast path when both layers stay strictly on the same linear sensible branch.
    const bool bothSolid = upperTemperature <= mantleEffectiveSolidusTemperatureKelvin &&
                           lowerTemperature <= mantleEffectiveSolidusTemperatureKelvin;
    const bool bothLiquid = upperTemperature >= mantleEffectiveLiquidusTemperatureKelvin &&
                            lowerTemperature >= mantleEffectiveLiquidusTemperatureKelvin;
    if (bothSolid || bothLiquid) {
        return (sensibleRate / (1.0 + sensibleRate)) * equilibriumTransfer;
    }

    // Safeguarded Newton-bisection on f(q) = q - K * (T_lower(H_lower - q) - T_upper(H_upper + q)) = 0.
    double lowBound = std::min(0.0, equilibriumTransfer);
    double highBound = std::max(0.0, equilibriumTransfer);
    double estimate = std::clamp((sensibleRate / (1.0 + sensibleRate)) * equilibriumTransfer, lowBound, highBound);
    double warmUpper = upperTemperature;
    double warmLower = lowerTemperature;
    const double tolerance = 1.0e-12 * std::max(std::abs(equilibriumTransfer), 1.0);

    for (int iteration = 0; iteration < 32; ++iteration) {
        warmUpper = invertMantleLayerTemperatureFastKelvin(upperEnthalpy + estimate, upperLayer, warmUpper);
        warmLower = invertMantleLayerTemperatureFastKelvin(lowerEnthalpy - estimate, lowerLayer, warmLower);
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
        const double upperCapacity = (warmUpper <= mantleEffectiveSolidusTemperatureKelvin ||
                                      warmUpper >= mantleEffectiveLiquidusTemperatureKelvin)
                                         ? upperLayer.sensibleHeatCapacityJoulesPerSquareMeterKelvin
                                         : computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
                                               warmUpper, upperLayer.columnMassKilogramsPerSquareMeter);
        const double lowerCapacity = (warmLower <= mantleEffectiveSolidusTemperatureKelvin ||
                                      warmLower >= mantleEffectiveLiquidusTemperatureKelvin)
                                         ? lowerLayer.sensibleHeatCapacityJoulesPerSquareMeterKelvin
                                         : computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
                                               warmLower, lowerLayer.columnMassKilogramsPerSquareMeter);
        const double derivative = 1.0 + conductanceTimesStep * (1.0 / upperCapacity + 1.0 / lowerCapacity);
        const double newtonCandidate = estimate - residual / derivative;
        estimate = (newtonCandidate > lowBound && newtonCandidate < highBound) ? newtonCandidate
                                                                               : 0.5 * (lowBound + highBound);
    }
    return std::clamp(estimate, std::min(0.0, equilibriumTransfer), std::max(0.0, equilibriumTransfer));
}

} // namespace

bool applyConservativeMantleVerticalMixing(
    std::size_t cellCount, const SecularThermalConfiguration& configuration, double stepDeltaSeconds,
    std::span<const double> upperMantleColumnMasses, double lowerMantleColumnMassKilogramsPerSquareMeter,
    std::span<const double> startDynamicViscositiesPascalSeconds, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, std::span<double> upperMantleTemperaturesInOut,
    std::span<double> lowerMantleTemperaturesInOut, std::span<double> upperMantleRadiogenicMassesInOut,
    std::span<double> lowerMantleRadiogenicMassesInOut) noexcept {
    bool mixRadiogenic = false;
    if (!std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 ||
        startDynamicViscositiesPascalSeconds.size() != cellCount ||
        !areDualLayerMantleFieldsValid(cellCount, upperMantleColumnMasses, lowerMantleColumnMassKilogramsPerSquareMeter,
                                       upperMantleEnthalpiesInOut, lowerMantleEnthalpiesInOut,
                                       upperMantleTemperaturesInOut, lowerMantleTemperaturesInOut) ||
        !areOptionalRadiogenicSpansValid(cellCount, upperMantleRadiogenicMassesInOut, lowerMantleRadiogenicMassesInOut,
                                         mixRadiogenic)) {
        return false;
    }

    constexpr double conductiveVerticalConductance =
        mantleThermalConductivityWattsPerMeterKelvin / (0.5 * mantleTotalThicknessMeters);
    constexpr double upperInterfaceConductance =
        mantleThermalConductivityWattsPerMeterKelvin / upperMantleThicknessMeters;
    constexpr double rayleighGeometryOverDiffusivity =
        (upperMantleReferenceDensityKilogramsPerCubicMeter * mantleThermalExpansivityPerKelvin *
         upperMantleThicknessMeters * upperMantleThicknessMeters * upperMantleThicknessMeters) /
        mantleMolecularThermalDiffusivitySquareMetersPerSecond;
    constexpr double maximumRayleighNumber = 1.0e24;

    const double surfaceGravity = configuration.surfaceGravityMetersPerSecondSquared;
    const bool convectionActive =
        configuration.enableMantleConvection && std::isfinite(surfaceGravity) && surfaceGravity > 0.0;
    const auto lowerLayer = buildMantleLayerThermalParameters(lowerMantleColumnMassKilogramsPerSquareMeter);

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double upperMass = upperMantleColumnMasses[cellIndex];
        const auto upperLayer = buildMantleLayerThermalParameters(upperMass);
        const double upperTemperature = invertMantleLayerTemperatureFastKelvin(
            upperMantleEnthalpiesInOut[cellIndex], upperLayer, upperMantleTemperaturesInOut[cellIndex]);
        const double lowerTemperature = invertMantleLayerTemperatureFastKelvin(
            lowerMantleEnthalpiesInOut[cellIndex], lowerLayer, lowerMantleTemperaturesInOut[cellIndex]);

        double rayleighBenardConductance = 0.0;
        double magmaTurbulentConductance = 0.0;
        if (convectionActive) {
            const double verticalTemperatureJump = lowerTemperature - upperTemperature;
            if (verticalTemperatureJump > 0.0) {
                const double gravityRatio = surfaceGravity / gravity::standardGravityMetersPerSecondSquared;
                const double magmaGravityScale = gravityRatio == 1.0 ? 1.0 : std::cbrt(gravityRatio);
                const double meanMeltFraction =
                    0.5 * (computeMantleMeltFraction(upperTemperature) + computeMantleMeltFraction(lowerTemperature));
                magmaTurbulentConductance = magmaGravityScale * computeMagmaOceanCouplingWeight(meanMeltFraction) *
                                            magmaOceanVerticalMixingCoefficientWattsPerSquareMeterKelvin;

                const double localViscosity = startDynamicViscositiesPascalSeconds[cellIndex];
                if (std::isfinite(localViscosity) && localViscosity > 0.0) {
                    const double rawRayleighNumber =
                        (rayleighGeometryOverDiffusivity * (surfaceGravity / localViscosity)) * verticalTemperatureJump;
                    const double localRayleighNumber = std::isfinite(rawRayleighNumber)
                                                           ? std::min(rawRayleighNumber, maximumRayleighNumber)
                                                           : maximumRayleighNumber;
                    if (localRayleighNumber > criticalRayleighBenardNumber) {
                        const double supercriticalExcess =
                            (localRayleighNumber - criticalRayleighBenardNumber) / criticalRayleighBenardNumber;
                        const double excessCubeRoot = std::cbrt(supercriticalExcess);
                        const double nusseltExcess = subgridVerticalNusseltPrefactor *
                                                     (supercriticalExcess / (1.0 + excessCubeRoot * excessCubeRoot));
                        rayleighBenardConductance = upperInterfaceConductance * nusseltExcess;
                    }
                }
            }
        }

        const double convectiveConductance = rayleighBenardConductance + magmaTurbulentConductance;
        const double verticalConductance = conductiveVerticalConductance + convectiveConductance;
        const double transferFromLowerToUpper = solveImplicitVerticalTransferJoulesPerSquareMeter(
            upperMantleEnthalpiesInOut[cellIndex], lowerMantleEnthalpiesInOut[cellIndex], upperTemperature,
            lowerTemperature, verticalConductance * stepDeltaSeconds, upperLayer, lowerLayer);

        upperMantleEnthalpiesInOut[cellIndex] += transferFromLowerToUpper;
        lowerMantleEnthalpiesInOut[cellIndex] -= transferFromLowerToUpper;
        upperMantleTemperaturesInOut[cellIndex] =
            invertMantleLayerTemperatureFastKelvin(upperMantleEnthalpiesInOut[cellIndex], upperLayer, upperTemperature);
        lowerMantleTemperaturesInOut[cellIndex] =
            invertMantleLayerTemperatureFastKelvin(lowerMantleEnthalpiesInOut[cellIndex], lowerLayer, lowerTemperature);

        // Convective vertical mass overturning implied by G_conv = m_dot * c_p remixes upper & lower mantle HPE.
        if (mixRadiogenic && convectiveConductance > 0.0) {
            const double massExchangePerSquareMeter =
                (convectiveConductance / mantleSpecificHeatCapacityJoulesPerKilogramKelvin) * stepDeltaSeconds;
            const double upperConcentration = upperMantleRadiogenicMassesInOut[cellIndex] / upperMass;
            const double lowerConcentration =
                lowerMantleRadiogenicMassesInOut[cellIndex] / lowerMantleColumnMassKilogramsPerSquareMeter;
            const double inverseReducedMass = (1.0 / upperMass) + (1.0 / lowerMantleColumnMassKilogramsPerSquareMeter);
            const double exchangeRate = massExchangePerSquareMeter * inverseReducedMass;
            const double mixingFraction = std::isfinite(exchangeRate) ? (exchangeRate / (1.0 + exchangeRate)) : 1.0;
            const double equilibriumTransfer =
                (upperMass / (upperMass + lowerMantleColumnMassKilogramsPerSquareMeter)) *
                    lowerMantleRadiogenicMassesInOut[cellIndex] -
                (lowerMantleColumnMassKilogramsPerSquareMeter /
                 (upperMass + lowerMantleColumnMassKilogramsPerSquareMeter)) *
                    upperMantleRadiogenicMassesInOut[cellIndex];
            const double radiogenicTransfer =
                lowerConcentration == upperConcentration ? 0.0 : (mixingFraction * equilibriumTransfer);
            upperMantleRadiogenicMassesInOut[cellIndex] += radiogenicTransfer;
            lowerMantleRadiogenicMassesInOut[cellIndex] -= radiogenicTransfer;
        }
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
