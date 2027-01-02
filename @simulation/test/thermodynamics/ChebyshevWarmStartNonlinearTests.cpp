// Nonlinear scalar & 2D tensor accuracy, extreme/NaN safety, Lambert W0 near DBL_MAX, and Highway chunk-parity checks.
#include "SimulationTestSupport.hpp"

#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-biosphere/fn/EvaluateTerrestrialFloraLaws.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "column-stratigraphy/fn/HorizonConstituentBreakdown.hpp"
#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"
#include "column-thermal/fn/TurbulentMeltBoundaryChebyshevTable.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ChebyshevApproximation.hpp"
#include "thermodynamics/fn/ChebyshevTensorApproximation.hpp"
#include "thermodynamics/fn/DepressedQuarticSolver.hpp"
#include "thermodynamics/fn/HighwayMathBatch.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

namespace derivean::simulation::test {
namespace {

void checkExtremeInputsAndNotANumberSafety(int& failures) {
    const double quietNotANumber = std::numeric_limits<double>::quiet_NaN();
    const double positiveInfinity = std::numeric_limits<double>::infinity();
    const double negativeInfinity = -std::numeric_limits<double>::infinity();
    const double maximumDouble = std::numeric_limits<double>::max();

    bool locatorAndTensorSafe = true;
    for (const double probe : {quietNotANumber, positiveInfinity, negativeInfinity, maximumDouble, -maximumDouble}) {
        const auto location =
            thermodynamics::locateUniformChebyshevPanel(thermodynamics::detail::depressedQuarticMultiplierTable, probe);
        locatorAndTensorSafe &= (location.panelIndex < 4U) && std::isfinite(location.normalizedCoordinate);
        const double piecewiseValue = thermodynamics::evaluatePiecewiseChebyshevTable(
            thermodynamics::detail::depressedQuarticMultiplierTable, probe);
        locatorAndTensorSafe &= std::isfinite(piecewiseValue);
        const double tensorFirstProbe = thermodynamics::evaluateTiledBicubicChebyshevTensor(
            columnThermal::detail::turbulentMeltBoundaryMultiplierTensor, probe, 0.5);
        const double tensorSecondProbe = thermodynamics::evaluateTiledBicubicChebyshevTensor(
            columnThermal::detail::turbulentMeltBoundaryMultiplierTensor, 0.5, probe);
        const double tensorBothProbe = thermodynamics::evaluateTiledBicubicChebyshevTensor(
            columnThermal::detail::turbulentMeltBoundaryMultiplierTensor, probe, probe);
        locatorAndTensorSafe &=
            std::isfinite(tensorFirstProbe) && std::isfinite(tensorSecondProbe) && std::isfinite(tensorBothProbe);
    }
    requireSimulationCondition(
        failures, locatorAndTensorSafe,
        "Piecewise Chebyshev panel locator and 2D bicubic tensor handle NaN, +/-inf, and +/-DBL_MAX with zero UB");

    bool quarticExtremeSafe = true;
    const std::array<std::array<double, 4U>, 12U> quarticProbes{{
        {quietNotANumber, 1.0, 1.0e4, 1.0},
        {5.0e-8, quietNotANumber, 1.0e4, 1.0},
        {5.0e-8, 1.0, quietNotANumber, 1.0},
        {5.0e-8, 1.0, 1.0e4, quietNotANumber},
        {positiveInfinity, 1.0, 1.0e4, 1.0},
        {5.0e-8, positiveInfinity, 1.0e4, 1.0},
        {5.0e-8, 1.0, positiveInfinity, 1.0},
        {5.0e-8, 1.0, 1.0e300, 1.0},
        {1.0e-100, 1.0, 1.0e300, 1.0},
        {1.0, 1.0e250, 1.0e300, 1.0},
        {1.0, 1.0, maximumDouble, 1.0},
        {maximumDouble, maximumDouble, maximumDouble, 0.0},
    }};
    for (const auto& probe : quarticProbes) {
        const double solved =
            thermodynamics::solveDepressedQuarticPositiveRoot(probe[0U], probe[1U], probe[2U], probe[3U], probe[3U]);
        const double expectedFloor = std::isfinite(probe[3U]) ? probe[3U] : 0.0;
        quarticExtremeSafe &= std::isfinite(solved) && solved >= expectedFloor;
    }
    const double hugeExact = thermodynamics::solveDepressedQuarticPositiveRoot(1.0, 1.0, 1.0e300, 0.0);
    quarticExtremeSafe &= std::abs(hugeExact - 1.0e75) / 1.0e75 < 1.0e-14;
    requireSimulationCondition(
        failures, quarticExtremeSafe,
        "Depressed quartic solver handles NaN, +inf, 1e300, and DBL_MAX safely without overflow or UB");

    bool turbulentBoundaryExtremeSafe = true;
    for (const double temperature : {quietNotANumber, positiveInfinity, negativeInfinity, 1.0e8, maximumDouble}) {
        for (const double prefactor : {quietNotANumber, positiveInfinity, 1.0e-300, 450.0, 1.0e300}) {
            const double cubeRootDrop =
                columnThermal::detail::solveTurbulentMeltBoundaryCubeRootDrop(temperature, prefactor, 0.92, 350.0);
            turbulentBoundaryExtremeSafe &= std::isfinite(cubeRootDrop) && cubeRootDrop >= 0.0;
        }
    }
    double maximumTurbulentRelativeError = 0.0;
    for (const double interiorTemperature : {1500.0, 2200.0, 3500.0, 6000.0, 1.0e5}) {
        for (const double prefactor : {0.5, 45.0, 450.0, 5000.0}) {
            for (const double downwellingFlux : {0.0, 350.0, 1.0e5}) {
                const double actual = columnThermal::detail::solveTurbulentMeltBoundaryCubeRootDrop(
                    interiorTemperature, prefactor, 0.92, downwellingFlux);
                const double radiationFactor = 0.92 * 5.670374419e-8;
                const double interiorFourth =
                    interiorTemperature * interiorTemperature * interiorTemperature * interiorTemperature;
                const double excess = radiationFactor * interiorFourth - downwellingFlux;
                if (!(excess > 0.0)) {
                    continue;
                }
                double low = 0.0;
                double high =
                    std::min(std::sqrt(std::sqrt(excess / prefactor)), std::cbrt(interiorTemperature - 2.725));
                for (int iteration = 0; iteration < 80; ++iteration) {
                    const double midpoint = 0.5 * (low + high);
                    const double skin = interiorTemperature - midpoint * midpoint * midpoint;
                    const double skinSquared = skin * skin;
                    const double midpointSquared = midpoint * midpoint;
                    const double residual = radiationFactor * skinSquared * skinSquared -
                                            prefactor * midpointSquared * midpointSquared - downwellingFlux;
                    (residual > 0.0 ? low : high) = midpoint;
                }
                const double expected = 0.5 * (low + high);
                if (expected > 1.0e-9) {
                    maximumTurbulentRelativeError =
                        std::max(maximumTurbulentRelativeError, std::abs(actual - expected) / expected);
                }
            }
        }
    }
    requireSimulationCondition(
        failures, turbulentBoundaryExtremeSafe && maximumTurbulentRelativeError < 1.0e-11,
        "Turbulent melt boundary solver stays finite on NaN/+inf/1e8 K/DBL_MAX and keeps < 1e-11 accuracy");

    bool lambertNearMaxAccurate = (columnBiosphere::evaluatePrincipalLambertW(quietNotANumber) == 0.0);
    for (const double hugeArgument : {1.0e300, 0.5 * maximumDouble, 0.999 * maximumDouble, maximumDouble}) {
        const double solved = columnBiosphere::evaluatePrincipalLambertW(hugeArgument);
        const double logTarget = std::log(hugeArgument);
        const double logResidual = std::abs((solved + std::log(solved)) - logTarget) / logTarget;
        lambertNearMaxAccurate &= std::isfinite(solved) && solved > 0.0 && logResidual < 1.0e-14;
    }
    requireSimulationCondition(
        failures, lambertNearMaxAccurate,
        "Principal Lambert W0(x) converges accurately (< 1e-14 rel) near DBL_MAX without exp overflow");

    const std::vector<double> pressures{0.0,    -5.0,    1.0e6,   1.0e8,   3.0e9,   12.0e9,  25.0e9,
                                        60.0e9, 135.0e9, 240.0e9, 400.0e9, 750.0e9, 1000.0e9};
    std::vector<double> wholeBatch(pressures.size(), 0.0);
    thermodynamics::evaluateSimonGlatzelBatchHighway(thermodynamics::forsteriteEquationOfState.solidus,
                                                     pressures.data(), wholeBatch.data(), pressures.size());
    bool chunkBoundaryBitwiseIdentical = true;
    std::vector<double> splitBatch(pressures.size(), 0.0);
    for (std::size_t splitIndex = 1U; splitIndex < pressures.size(); ++splitIndex) {
        thermodynamics::evaluateSimonGlatzelBatchHighway(thermodynamics::forsteriteEquationOfState.solidus,
                                                         pressures.data(), splitBatch.data(), splitIndex);
        thermodynamics::evaluateSimonGlatzelBatchHighway(thermodynamics::forsteriteEquationOfState.solidus,
                                                         pressures.data() + splitIndex, splitBatch.data() + splitIndex,
                                                         pressures.size() - splitIndex);
        for (std::size_t index = 0U; index < pressures.size(); ++index) {
            chunkBoundaryBitwiseIdentical &=
                std::bit_cast<std::uint64_t>(splitBatch[index]) == std::bit_cast<std::uint64_t>(wholeBatch[index]);
        }
    }
    requireSimulationCondition(
        failures, chunkBoundaryBitwiseIdentical,
        "Highway Simon-Glatzel batch produces 100% bitwise identical outputs across every chunk split boundary");
}

} // namespace

void runChebyshevWarmStartNonlinearChecks(int& failures) {
    double maximumBoilingErrorKelvin = 0.0;
    const auto referenceBoiling = [](double pressurePascals) noexcept {
        double low = 110.0;
        double high = columnAtmosphere::waterCriticalPointTemperatureKelvin;
        for (int iteration = 0; iteration < 64; ++iteration) {
            const double midpoint = 0.5 * (low + high);
            if (columnAtmosphere::computeWaterSaturationVaporPressurePascals(midpoint) >= pressurePascals) {
                high = midpoint;
            } else {
                low = midpoint;
            }
        }
        return 0.5 * (low + high);
    };
    const double criticalPressure = columnAtmosphere::waterCriticalPointPressurePascals;
    for (const double pressure :
         {1.0e-11, 1.0e-5, 1.0, 611.65, 611.6570695, 611.657071, 101325.0, 1.0e6, 10.0e6,
          criticalPressure * (1.0 - 1.0e-3), criticalPressure * (1.0 - 1.0e-6), criticalPressure * (1.0 - 1.0e-9)}) {
        const double actual = columnHydrosphere::computeWaterBoilingPointKelvin(pressure);
        const double expected = referenceBoiling(pressure);
        maximumBoilingErrorKelvin = std::max(maximumBoilingErrorKelvin, std::abs(actual - expected));
    }

    double maximumLatentRelative = 0.0;
    for (int sampleIndex = 0; sampleIndex <= 646; sampleIndex += 5) {
        const double temperature = static_cast<double>(sampleIndex);
        const double actual = columnAtmosphere::computeWaterLatentHeatOfVaporizationJoulesPerKilogram(temperature);
        const double reducedDistance = (columnAtmosphere::waterCriticalPointTemperatureKelvin - temperature) /
                                       (columnAtmosphere::waterCriticalPointTemperatureKelvin -
                                        columnAtmosphere::waterBoilingPointTemperatureKelvin);
        const double expected =
            columnAtmosphere::waterLatentHeatAtBoilingJoulesPerKilogram *
            std::max(0.0, (std::pow(reducedDistance + 0.03, 0.38) - 0.26381900423433419) / 0.74747666025681991);
        if (expected > 1.0) {
            maximumLatentRelative = std::max(maximumLatentRelative, std::abs(actual - expected) / expected);
        }
    }
    requireSimulationCondition(failures, maximumBoilingErrorKelvin < 1.0e-9 && maximumLatentRelative < 1.0e-13,
                               "H2O boiling-point inversion (< 1e-9 K incl. triple/critical) and Watson latent heat "
                               "(< 1e-13 rel) match exact references");

    double maximumAthyError = 0.0;
    for (const double surfacePorosity : {0.05, 0.25, 0.49, 0.63, 0.80}) {
        for (const double solidThickness : {1.0e-3, 1.0, 50.0, 500.0, 2000.0, 10000.0, 40000.0, 150000.0, 1.0e8}) {
            constexpr double decay = 5.1e-4;
            const double actual = columnStratigraphy::computeSelfCompactedDepositionalPorosityFraction(
                surfacePorosity, decay, solidThickness);
            double bulk = solidThickness / std::max(1.0 - surfacePorosity, 0.05);
            for (int iteration = 0; iteration < 24; ++iteration) {
                const double factor = std::exp(-std::min(decay * bulk, 60.0));
                bulk =
                    std::max(solidThickness, bulk - (bulk - surfacePorosity * (1.0 - factor) / decay - solidThickness) /
                                                        std::max(1.0 - surfacePorosity * factor, 0.05));
            }
            const double expected = static_cast<double>(static_cast<float>(1.0 - solidThickness / bulk));
            maximumAthyError = std::max(maximumAthyError, std::abs(actual - expected));
        }
    }

    double maximumLambertRelative = 0.0;
    for (const double argument : {1.0e-12, 1.0e-4, 0.25, 0.999, 1.0, 2.5, 20.0, 500.0, 1.0e6, 1.0e12, 1.0e60}) {
        const double actual = columnBiosphere::evaluatePrincipalLambertW(argument);
        double reference = argument < 1.0 ? argument : std::log(argument);
        for (int iteration = 0; iteration < 32; ++iteration) {
            const double exponential = std::exp(reference);
            const double residual = reference * exponential - argument;
            reference =
                std::max(0.0, reference - residual / (exponential * (reference + 1.0) -
                                                      ((reference + 2.0) * residual) / (2.0 * reference + 2.0)));
        }
        maximumLambertRelative = std::max(maximumLambertRelative, std::abs(actual - reference) / reference);
    }
    if (currentTest.verbose) {
        std::printf("  [Accuracy] boilingAbs=%.3e K latentRel=%.3e athyAbs=%.3e lambertRel=%.3e\n",
                    maximumBoilingErrorKelvin, maximumLatentRelative, maximumAthyError, maximumLambertRelative);
    }
    requireSimulationCondition(
        failures, maximumAthyError < 1.0e-6 && maximumLambertRelative < 1.0e-14,
        "Athy 2D Chebyshev porosity (< 1e-6 float) and Lambert W0 (< 1e-14 rel across 1e-12..1e60) "
        "match exact references");
    checkExtremeInputsAndNotANumberSafety(failures);
}

} // namespace derivean::simulation::test
