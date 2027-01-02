// Footprint (< 32 KB L1D) and accuracy verification for Issue #878 consteval Chebyshev / Tensor warm-starts.
#include "SimulationTestSupport.hpp"

#include "column-atmosphere/fn/VolatileSaturationChebyshevTables.hpp"
#include "column-biosphere/fn/LambertWChebyshevTable.hpp"
#include "column-stratigraphy/fn/AthyPorosityChebyshevTable.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "column-thermal/fn/TurbulentMeltBoundaryChebyshevTable.hpp"
#include "planet-columns/fn/DecompressionSolidusChebyshevTable.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "thermodynamics/fn/ChebyshevElementaryFunctions.hpp"
#include "thermodynamics/fn/DepressedQuarticSolver.hpp"
#include "thermodynamics/fn/HighwayMathBatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
void runChebyshevWarmStartNonlinearChecks(int& failures);
void runChebyshevWarmStartCoupledAndEdgeChecks(int& failures);

namespace {

inline constexpr std::size_t totalChebyshevLookupTableBytes =
    thermodynamics::depressedQuarticChebyshevTableBytes + thermodynamics::elementaryChebyshevTableBytes +
    columnAtmosphere::detail::waterBoilingChebyshevTableBytes +
    columnAtmosphere::detail::waterLatentHeatChebyshevTableBytes +
    columnStratigraphy::detail::athyPorosityChebyshevTableBytes +
    planetColumns::detail::decompressionSolidusChebyshevTableBytes +
    columnThermal::detail::turbulentMeltBoundaryChebyshevTableBytes +
    columnBiosphere::detail::lambertWChebyshevTableBytes;

static_assert(totalChebyshevLookupTableBytes < 32U * 1024U,
              "Combined consteval Chebyshev/Tensor lookup tables must stay strictly L1D-resident (< 32 KB)");
static_assert(totalChebyshevLookupTableBytes == 5232U,
              "Exact aggregate consteval Chebyshev/Tensor footprint regression guard");

[[nodiscard]] double referenceDepressedQuartic(double radiationFactor, double linearConductance,
                                               double rightHandSide) noexcept {
    double low = 0.0;
    double high = std::sqrt(std::sqrt(rightHandSide / radiationFactor));
    for (int iteration = 0; iteration < 80; ++iteration) {
        const double midpoint = 0.5 * (low + high);
        const double midpointSquared = midpoint * midpoint;
        const double residual =
            radiationFactor * midpointSquared * midpointSquared + linearConductance * midpoint - rightHandSide;
        if (residual >= 0.0) {
            high = midpoint;
        } else {
            low = midpoint;
        }
    }
    return 0.5 * (low + high);
}

void checkDepressedQuarticAndSurfaceCell(int& failures) {
    double maximumRelativeError = 0.0;
    for (const double radiationFactor : {1.0e-11, 5.0e-8, 1.0e-6}) {
        for (int ratioIndex = -8; ratioIndex <= 8; ++ratioIndex) {
            const double rightHandSide = 1.0e4;
            const double radiativeBound = std::sqrt(std::sqrt(rightHandSide / radiationFactor));
            const double conductance =
                std::pow(10.0, 0.5 * static_cast<double>(ratioIndex)) * (rightHandSide / radiativeBound);
            const double actual =
                columnThermal::solveDepressedQuarticTemperatureKelvin(radiationFactor, conductance, rightHandSide, 0.0);
            const double expected = referenceDepressedQuartic(radiationFactor, conductance, rightHandSide);
            maximumRelativeError = std::max(maximumRelativeError, std::abs(actual - expected) / expected);
        }
    }
    requireSimulationCondition(failures, maximumRelativeError < 1.0e-14,
                               "Depressed quartic Chebyshev + 1 FMA Newton achieves < 1e-14 relative error");

    surfaceFlow::SurfaceFlowCellState cell{};
    cell.specificHeatCapacityJoulesPerKilogramKelvin = 1200.0;
    cell.latentHeatOfFusionJoulesPerKilogram = 4.5e5;
    cell.solidusTemperatureKelvin = 1320.0;
    cell.liquidusTemperatureKelvin = 1520.0;
    cell.surfaceEmissivity = 0.94;
    cell.substrateConductanceWattsPerSquareMeterKelvin = 8.0;
    cell.substrateTemperatureKelvin = 450.0;
    cell.solarIrradianceWattsPerSquareMeter = 900.0;
    cell.surfaceAlbedo = 0.1;
    double maximumCellResidual = 0.0;
    for (const double startTemperature : {250.0, 1280.0, 1410.0, 1515.0, 2100.0}) {
        const double mass = 3000.0;
        const double energy =
            mass * surfaceFlow::computeCellSpecificInternalEnergyJoulesPerKilogramInline(cell, startTemperature);
        const double solved =
            surfaceFlow::solveImplicitCellTemperatureKelvin(cell, mass, 1.0, 3600.0, energy, 2.725, startTemperature);
        const double radiation = cell.surfaceEmissivity * 5.670374419e-8 * 3600.0;
        const double conductance = cell.substrateConductanceWattsPerSquareMeterKelvin * 3600.0;
        const double source = energy + (1.0 - cell.surfaceAlbedo) * cell.solarIrradianceWattsPerSquareMeter * 3600.0 +
                              radiation * std::pow(2.725, 4.0) + conductance * cell.substrateTemperatureKelvin;
        const double residual =
            mass * surfaceFlow::computeCellSpecificInternalEnergyJoulesPerKilogramInline(cell, solved) +
            radiation * std::pow(solved, 4.0) + conductance * solved - source;
        maximumCellResidual = std::max(maximumCellResidual, std::abs(residual) / std::max(std::abs(source), 1.0));
    }
    if (currentTest.verbose) {
        std::printf("  [Accuracy] quarticRel=%.3e cellResidual=%.3e\n", maximumRelativeError, maximumCellResidual);
    }
    requireSimulationCondition(failures, maximumCellResidual < 1.0e-12,
                               "SurfaceFlow unified 3-segment depressed quartic closes energy residual < 1e-12");
}

void checkElementaryFunctionsAndHighwayParity(int& failures) {
    double maximumErrorFunctionAbsolute = 0.0;
    double maximumErrorFunctionRelative = 0.0;
    std::vector<double> errorInputs{};
    errorInputs.reserve(1201U);
    for (int sampleIndex = -600; sampleIndex <= 600; ++sampleIndex) {
        const double argument = 0.012 * static_cast<double>(sampleIndex);
        errorInputs.push_back(argument);
        const double actual = thermodynamics::evaluateChebyshevErrorFunction(argument);
        const double expected = std::erf(argument);
        const double absoluteError = std::abs(actual - expected);
        maximumErrorFunctionAbsolute = std::max(maximumErrorFunctionAbsolute, absoluteError);
        if (std::abs(expected) > 1.0e-12) {
            maximumErrorFunctionRelative = std::max(maximumErrorFunctionRelative, absoluteError / std::abs(expected));
        }
    }
    std::vector<double> highwayOutputs(errorInputs.size(), 0.0);
    thermodynamics::evaluateChebyshevErrorFunctionBatchHighway(errorInputs.data(), highwayOutputs.data(),
                                                               errorInputs.size());
    double maximumHighwayParityError = 0.0;
    for (std::size_t index = 0U; index < errorInputs.size(); ++index) {
        maximumHighwayParityError = std::max(
            maximumHighwayParityError,
            std::abs(highwayOutputs[index] - thermodynamics::evaluateChebyshevErrorFunction(errorInputs[index])));
    }
    if (currentTest.verbose) {
        std::printf("  [Accuracy] erf maxAbs=%.3e maxRel=%.3e highwayParity=%.3e\n", maximumErrorFunctionAbsolute,
                    maximumErrorFunctionRelative, maximumHighwayParityError);
    }
    requireSimulationCondition(
        failures,
        maximumErrorFunctionAbsolute < 1.0e-15 && maximumErrorFunctionRelative < 1.0e-15 &&
            maximumHighwayParityError < 1.0e-15,
        "Consteval piecewise Chebyshev erf(z) (< 1 KB) and Highway batch match std::erf within < 1e-15");

    double maximumExponentialRelative = 0.0;
    for (int sampleIndex = -700; sampleIndex <= 700; sampleIndex += 3) {
        const double exponent = static_cast<double>(sampleIndex) * 0.997;
        const double actual = thermodynamics::evaluateChebyshevExponential(exponent);
        const double expected = std::exp(exponent);
        maximumExponentialRelative = std::max(maximumExponentialRelative, std::abs(actual - expected) / expected);
    }
    double maximumLogarithmOnePlusRelative = 0.0;
    for (const double argument : {1.0e-12, 1.0e-6, 0.01, 0.25, 0.35, 0.36, 1.0, 10.0, 1.0e6, 1.0e15}) {
        const double actual = thermodynamics::evaluateChebyshevLogarithmOnePlus(argument);
        const double expected = std::log1p(argument);
        maximumLogarithmOnePlusRelative =
            std::max(maximumLogarithmOnePlusRelative, std::abs(actual - expected) / expected);
    }
    double maximumThreeFifthsRelative = 0.0;
    for (const double pressure : {1.0e-9, 1.0e-4, 0.05, 0.75, 1.0, 3.5, 25.0, 400.0, 1.0e8}) {
        const double actual = thermodynamics::evaluateChebyshevThreeFifthsPower(pressure);
        const double expected = std::pow(pressure, 0.60);
        maximumThreeFifthsRelative = std::max(maximumThreeFifthsRelative, std::abs(actual - expected) / expected);
    }
    if (currentTest.verbose) {
        std::printf("  [Accuracy] expRel=%.3e log1pRel=%.3e pow06Rel=%.3e\n", maximumExponentialRelative,
                    maximumLogarithmOnePlusRelative, maximumThreeFifthsRelative);
    }
    requireSimulationCondition(
        failures,
        maximumExponentialRelative < 1.0e-14 && maximumLogarithmOnePlusRelative < 1.0e-14 &&
            maximumThreeFifthsRelative < 1.0e-14,
        "Consteval Chebyshev exp, log1p, and x^0.60 match IEEE-754 std:: references within < 1e-14");
}

} // namespace

int runChebyshevWarmStartTests() {
    int failures = 0;
    if (currentTest.verbose) {
        std::printf("  [Chebyshev Footprint] total=%zu B (< 32768 B): quartic=%zu B, elementary=%zu B (erf=%zu B, "
                    "exp=%zu B, log=%zu B, pow06=%zu B), boiling=%zu B, latent=%zu B, athy=%zu B, solidus=%zu B, "
                    "turbulentMelt=%zu B, lambert=%zu B\n",
                    totalChebyshevLookupTableBytes, thermodynamics::depressedQuarticChebyshevTableBytes,
                    thermodynamics::elementaryChebyshevTableBytes, thermodynamics::errorFunctionChebyshevTableBytes,
                    thermodynamics::exponentialChebyshevTableBytes, thermodynamics::logarithmChebyshevTableBytes,
                    thermodynamics::threeFifthsPowerChebyshevTableBytes,
                    columnAtmosphere::detail::waterBoilingChebyshevTableBytes,
                    columnAtmosphere::detail::waterLatentHeatChebyshevTableBytes,
                    columnStratigraphy::detail::athyPorosityChebyshevTableBytes,
                    planetColumns::detail::decompressionSolidusChebyshevTableBytes,
                    columnThermal::detail::turbulentMeltBoundaryChebyshevTableBytes,
                    columnBiosphere::detail::lambertWChebyshevTableBytes);
    }
    checkDepressedQuarticAndSurfaceCell(failures);
    checkElementaryFunctionsAndHighwayParity(failures);
    runChebyshevWarmStartNonlinearChecks(failures);
    runChebyshevWarmStartCoupledAndEdgeChecks(failures);
    return failures;
}

} // namespace derivean::simulation::test
