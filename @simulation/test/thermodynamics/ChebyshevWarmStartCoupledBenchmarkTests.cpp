// Coupled nonlinear solver before/after benchmarks for Issue #878 (quartic, surface cell, solidus, magma ocean).
#include "thermodynamics/ChebyshevWarmStartBenchmarkSupport.hpp"

#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "planet-columns/fn/ColumnDecompressionEquilibrium.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
namespace {

[[nodiscard]] double legacyDepressedQuarticNewton(double radiationFactor, double linearConductance,
                                                  double rightHandSide, int& iterationsOut) noexcept {
    double temperature = std::min(rightHandSide / std::max(linearConductance, 1.0e-30),
                                  std::sqrt(std::sqrt(rightHandSide / radiationFactor)));
    for (int iteration = 0; iteration < 16; ++iteration) {
        ++iterationsOut;
        const double squared = temperature * temperature;
        const double step = (radiationFactor * squared * squared + linearConductance * temperature - rightHandSide) /
                            (4.0 * radiationFactor * squared * temperature + linearConductance);
        temperature = std::max(0.0, temperature - step);
        if (std::abs(step) <= 1.0e-13 * std::max(temperature, 1.0)) {
            break;
        }
    }
    return temperature;
}

[[nodiscard]] double legacyCellSurfaceTemperature(const surfaceFlow::SurfaceFlowCellState& cell, double mass,
                                                  double stepSeconds, double energy, double guess,
                                                  int& iterationsOut) noexcept {
    const double radiation = cell.surfaceEmissivity * 5.670374419e-8 * stepSeconds;
    const double conductance = cell.substrateConductanceWattsPerSquareMeterKelvin * stepSeconds;
    const double source = energy + (1.0 - cell.surfaceAlbedo) * cell.solarIrradianceWattsPerSquareMeter * stepSeconds +
                          radiation * 55.14045 + conductance * cell.substrateTemperatureKelvin;
    double low = 1.0;
    double high = 2500.0;
    double candidate = std::clamp(guess, low, high);
    for (int iteration = 0; iteration < 64; ++iteration) {
        ++iterationsOut;
        const double squared = candidate * candidate;
        const double value =
            mass * surfaceFlow::computeCellSpecificInternalEnergyJoulesPerKilogramInline(cell, candidate) +
            radiation * squared * squared + conductance * candidate - source;
        if (value < 0.0) {
            low = candidate;
        } else {
            high = candidate;
        }
        if (std::abs(value) <= 1.0e-12 * std::max(std::abs(source), 1.0) || (high - low) <= 1.0e-13 * candidate) {
            break;
        }
        const double capacity =
            (candidate >= cell.solidusTemperatureKelvin && candidate <= cell.liquidusTemperatureKelvin)
                ? (cell.specificHeatCapacityJoulesPerKilogramKelvin +
                   cell.latentHeatOfFusionJoulesPerKilogram /
                       (cell.liquidusTemperatureKelvin - cell.solidusTemperatureKelvin))
                : cell.specificHeatCapacityJoulesPerKilogramKelvin;
        const double next = candidate - value / (mass * capacity + 4.0 * radiation * squared * candidate + conductance);
        candidate = (next > low && next < high) ? next : 0.5 * (low + high);
    }
    return candidate;
}

[[nodiscard]] double legacySolidusCrossingDepth(double logRatio, double lidDepth, double maximumDepth, double felsic,
                                                double basalt, double gravity, double adiabatExponent,
                                                int& iterationsOut) noexcept {
    const auto& solidus = thermodynamics::forsteriteEquationOfState.solidus;
    const double pressureScale = solidus.pressureScalePascals;
    double low = lidDepth;
    double high = maximumDepth;
    double candidate = 0.5 * (low + high);
    for (int iteration = 0; iteration < 10 && (high - low) > 1.0e-3; ++iteration) {
        ++iterationsOut;
        const auto [pressure, gradient] =
            planetColumns::detail::evaluateLithostaticPressureAndGradient(candidate, felsic, basalt, gravity);
        const double residual =
            solidus.exponent * std::log1p(pressure / pressureScale) - adiabatExponent * candidate - logRatio;
        if (std::abs(residual) <= 1.0e-12) {
            return candidate;
        }
        (residual < 0.0 ? low : high) = candidate;
        const double slope = (solidus.exponent * gradient) / (pressureScale + pressure) - adiabatExponent;
        const double newton = slope > 1.0e-18 ? (candidate - residual / slope) : 0.5 * (low + high);
        candidate = (newton > low && newton < high) ? newton : 0.5 * (low + high);
    }
    return 0.5 * (low + high);
}

[[nodiscard]] double legacyMagmaBoundaryCubeRoot(double interiorTemperature, double prefactor, double emissivity,
                                                 double downwellingFlux, int& iterationsOut) noexcept {
    const double radiationFactor = emissivity * 5.670374419e-8;
    const double interiorSquared = interiorTemperature * interiorTemperature;
    const double excess = radiationFactor * interiorSquared * interiorSquared - downwellingFlux;
    double high = std::min(std::sqrt(std::sqrt(excess / prefactor)), std::cbrt(interiorTemperature - 2.725));
    double low = 0.0;
    double drop = high;
    for (int iteration = 0; iteration < 32; ++iteration) {
        ++iterationsOut;
        const double dropSquared = drop * drop;
        const double skin = interiorTemperature - dropSquared * drop;
        const double skinThird = skin * skin * skin;
        const double residual =
            radiationFactor * skinThird * skin - prefactor * dropSquared * dropSquared - downwellingFlux;
        (residual > 0.0 ? low : high) = drop;
        const double step =
            residual / std::max(4.0 * dropSquared * (3.0 * radiationFactor * skinThird + prefactor * drop), 1.0e-30);
        if (std::abs(step) <= 1.0e-11 * std::max(1.0, drop) || (high - low) <= 1.0e-11 * std::max(1.0, drop)) {
            break;
        }
        const double next = drop + step;
        drop = (next > low && next < high) ? next : 0.5 * (low + high);
    }
    return drop;
}

} // namespace

void runChebyshevWarmStartCoupledBenchmarks(std::size_t sampleCount) {
    std::vector<double> conductances(sampleCount);
    std::vector<double> potentialTemperatures(sampleCount);
    std::vector<double> magmaTemperatures(sampleCount);
    for (std::size_t index = 0U; index < sampleCount; ++index) {
        const double fraction = static_cast<double>(index) / static_cast<double>(sampleCount - 1U);
        conductances[index] = 0.05 * std::exp(11.0 * fraction);
        potentialTemperatures[index] = 1520.0 + 480.0 * fraction;
        magmaTemperatures[index] = 1650.0 + 1350.0 * fraction;
    }

    int legacyQuarticIterations = 0;
    const double quarticBefore = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        int iterations = 0;
        for (const double conductance : conductances) {
            sum += legacyDepressedQuarticNewton(5.1e-8, conductance, 1.0e4, iterations);
        }
        legacyQuarticIterations = iterations;
        return sum;
    });
    const double quarticAfter = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (const double conductance : conductances) {
            sum += columnThermal::solveDepressedQuarticTemperatureKelvin(5.1e-8, conductance, 1.0e4, 0.0);
        }
        return sum;
    });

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
    std::vector<double> cellEnergies(sampleCount);
    for (std::size_t index = 0U; index < sampleCount; ++index) {
        const double start = 1100.0 + 700.0 * (static_cast<double>(index) / static_cast<double>(sampleCount));
        cellEnergies[index] =
            3000.0 * surfaceFlow::computeCellSpecificInternalEnergyJoulesPerKilogramInline(cell, start);
    }
    int legacyCellIterations = 0;
    const double cellBefore = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        int iterations = 0;
        for (const double energy : cellEnergies) {
            sum += legacyCellSurfaceTemperature(cell, 3000.0, 3600.0, energy, 500.0, iterations);
        }
        legacyCellIterations = iterations;
        return sum;
    });
    const double cellAfter = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (const double energy : cellEnergies) {
            sum += surfaceFlow::solveImplicitCellTemperatureKelvin(cell, 3000.0, 1.0, 3600.0, energy, 2.725, 500.0);
        }
        return sum;
    });

    const double adiabatExponent =
        (thermodynamics::forsteriteEquationOfState.thermalExpansionCoefficientPerKelvin * 9.81) /
        thermodynamics::forsteriteEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin;
    const double maximumDepth = planetColumns::computeMaximumDecompressionSearchDepthMeters(9.81);
    const auto solidusCurveAtDepth = [adiabatExponent](double depthMeters) noexcept {
        const auto& solidus = thermodynamics::forsteriteEquationOfState.solidus;
        const double pressure = planetColumns::computeLithostaticPressurePascals(depthMeters, 8000.0, 0.0, 9.81);
        return solidus.exponent * std::log1p(pressure / solidus.pressureScalePascals) - adiabatExponent * depthMeters;
    };
    const double lidCurve = solidusCurveAtDepth(12000.0);
    const double maximumCurve = solidusCurveAtDepth(maximumDepth);
    const double referenceSolidus = thermodynamics::forsteriteEquationOfState.solidus.referenceTemperatureKelvin;
    int legacySolidusIterations = 0;
    const double solidusBefore = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        int iterations = 0;
        for (const double potential : potentialTemperatures) {
            sum += legacySolidusCrossingDepth(std::log(potential / referenceSolidus), 12000.0, maximumDepth, 0.0,
                                              8000.0, 9.81, adiabatExponent, iterations);
        }
        legacySolidusIterations = iterations;
        return sum;
    });
    const double solidusAfter = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (const double potential : potentialTemperatures) {
            sum += planetColumns::detail::solveLogSpaceSolidusCrossingDepthMeters(
                std::log(potential / referenceSolidus), 12000.0, maximumDepth, lidCurve, maximumCurve, 0.0, 8000.0,
                9.81, adiabatExponent);
        }
        return sum;
    });

    int legacyMagmaIterations = 0;
    const double magmaBefore = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        int iterations = 0;
        for (const double interior : magmaTemperatures) {
            sum += legacyMagmaBoundaryCubeRoot(interior, 450.0, 0.92, 350.0, iterations);
        }
        legacyMagmaIterations = iterations;
        return sum;
    });
    const double magmaAfter = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (const double interior : magmaTemperatures) {
            sum += columnThermal::detail::solveTurbulentMagmaBoundaryCubeRootDrop(interior, 450.0, 0.92, 350.0);
        }
        return sum;
    });

    const auto printRow = [&](const char* label, double before, double after, int legacyIterations, const char* note) {
        std::printf("  %-34s : %7.3f ms -> %7.3f ms (%5.2fx) [legacy avg iters=%.1f -> %s]\n", label, before, after,
                    before / std::max(after, 1.0e-6),
                    static_cast<double>(legacyIterations) / static_cast<double>(sampleCount), note);
    };
    printRow("Depressed Quartic RT^4+GT=rhs", quarticBefore, quarticAfter, legacyQuarticIterations, "1.0");
    printRow("SurfaceFlow Implicit Cell Temp", cellBefore, cellAfter, legacyCellIterations, "1.0");
    printRow("Decompression Solidus Crossing", solidusBefore, solidusAfter, legacySolidusIterations, "1-2");
    printRow("Turbulent Magma-Ocean Boundary", magmaBefore, magmaAfter, legacyMagmaIterations, "1-2");
}

} // namespace derivean::simulation::test
