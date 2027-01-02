// Explicit before/after iteration-count and throughput benchmark suite for Issue #878 Chebyshev/Tensor warm-starts.
#include "SimulationTestSupport.hpp"
#include "thermodynamics/ChebyshevWarmStartBenchmarkSupport.hpp"

#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-biosphere/fn/EvaluateTerrestrialFloraLaws.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "column-stratigraphy/fn/HorizonConstituentBreakdown.hpp"
#include "thermodynamics/fn/ChebyshevElementaryFunctions.hpp"
#include "thermodynamics/fn/HydrousSolidusDepression.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
void runChebyshevWarmStartCoupledBenchmarks(std::size_t sampleCount);

namespace {

[[nodiscard]] double legacyWaterBoilingPointKelvin(double surfacePressurePascals, int& iterationsOut) noexcept {
    double low = 110.0;
    double high = columnAtmosphere::waterCriticalPointTemperatureKelvin;
    for (int iteration = 0; iteration < 52; ++iteration) {
        ++iterationsOut;
        const double midpoint = 0.5 * (low + high);
        if (columnAtmosphere::computeWaterSaturationVaporPressurePascals(midpoint) >= surfacePressurePascals) {
            high = midpoint;
        } else {
            low = midpoint;
        }
        if ((high - low) <= 1.0e-9) {
            break;
        }
    }
    return 0.5 * (low + high);
}

[[nodiscard]] float legacyAthyPorosity(double surfacePorosity, double decayPerMeter,
                                       double solidThicknessMeters) noexcept {
    double bulkThickness = solidThicknessMeters / std::max(1.0 - surfacePorosity, 0.05);
    const double inverseDecay = 1.0 / decayPerMeter;
    for (int iteration = 0; iteration < 4; ++iteration) {
        const double factor = std::exp(-std::min(decayPerMeter * bulkThickness, 60.0));
        const double residual = bulkThickness - surfacePorosity * inverseDecay * (1.0 - factor) - solidThicknessMeters;
        bulkThickness =
            std::max(solidThicknessMeters, bulkThickness - residual / std::max(1.0 - surfacePorosity * factor, 0.05));
    }
    return static_cast<float>(std::clamp(1.0 - solidThicknessMeters / bulkThickness, 0.0, surfacePorosity));
}

[[nodiscard]] double legacyLambertW(double argument, int& iterationsOut) noexcept {
    double estimate = argument < 1.0 ? argument : std::log1p(argument);
    for (int iteration = 0; iteration < 8; ++iteration) {
        ++iterationsOut;
        const double exponential = std::exp(estimate);
        const double residual = estimate * exponential - argument;
        const double denominator =
            exponential * (estimate + 1.0) - ((estimate + 2.0) * residual) / (2.0 * estimate + 2.0);
        const double step = residual / denominator;
        estimate = std::max(0.0, estimate - step);
        if (std::abs(step) <= 1.0e-14 * std::max(estimate, 1.0)) {
            break;
        }
    }
    return estimate;
}

} // namespace

int runChebyshevWarmStartBenchmarkTests() {
    constexpr std::size_t sampleCount = 40'962U;
    std::vector<double> pressures(sampleCount);
    std::vector<double> temperatures(sampleCount);
    std::vector<double> errorArguments(sampleCount);
    std::vector<double> lambertArguments(sampleCount);
    std::vector<double> solidThicknesses(sampleCount);
    std::vector<double> surfacePorosities(sampleCount);
    std::vector<double> hydrousPressures(sampleCount);
    for (std::size_t index = 0U; index < sampleCount; ++index) {
        const double fraction = static_cast<double>(index) / static_cast<double>(sampleCount - 1U);
        pressures[index] = std::exp(-20.0 + 36.8 * fraction);
        temperatures[index] = 200.0 + 440.0 * fraction;
        errorArguments[index] = -5.5 + 11.0 * fraction;
        lambertArguments[index] = std::exp(-6.0 + 24.0 * fraction);
        solidThicknesses[index] = 10.0 + 18000.0 * fraction;
        surfacePorosities[index] = 0.05 + 0.74 * std::fmod(fraction * 37.0, 1.0);
        hydrousPressures[index] = 0.05 + 12.0 * fraction;
    }

    int legacyBoilingIterations = 0;
    const double boilingBeforeMilliseconds = medianBenchmarkMilliseconds(5, [&]() {
        double sum = 0.0;
        int iterations = 0;
        for (const double pressure : pressures) {
            sum += legacyWaterBoilingPointKelvin(pressure, iterations);
        }
        legacyBoilingIterations = iterations;
        return sum;
    });
    const double boilingAfterMilliseconds = medianBenchmarkMilliseconds(5, [&]() {
        double sum = 0.0;
        for (const double pressure : pressures) {
            sum += columnHydrosphere::computeWaterBoilingPointKelvin(pressure);
        }
        return sum;
    });

    const double errorFunctionBeforeMilliseconds = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (const double argument : errorArguments) {
            sum += std::erf(argument);
        }
        return sum;
    });
    const double errorFunctionAfterMilliseconds = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (const double argument : errorArguments) {
            sum += thermodynamics::evaluateChebyshevErrorFunction(argument);
        }
        return sum;
    });

    const double latentBeforeMilliseconds = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (const double temperature : temperatures) {
            const double distance = (647.096 - temperature) / (647.096 - 373.15);
            sum +=
                2.2564e6 * std::max(0.0, (std::pow(distance + 0.03, 0.38) - 0.26381900423433419) / 0.74747666025681991);
        }
        return sum;
    });
    const double latentAfterMilliseconds = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (const double temperature : temperatures) {
            sum += columnAtmosphere::computeWaterLatentHeatOfVaporizationJoulesPerKilogram(temperature);
        }
        return sum;
    });

    const double athyBeforeMilliseconds = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (std::size_t index = 0U; index < sampleCount; ++index) {
            sum += legacyAthyPorosity(surfacePorosities[index], 5.1e-4, solidThicknesses[index]);
        }
        return sum;
    });
    const double athyAfterMilliseconds = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (std::size_t index = 0U; index < sampleCount; ++index) {
            sum += columnStratigraphy::computeSelfCompactedDepositionalPorosityFraction(
                surfacePorosities[index], 5.1e-4, solidThicknesses[index]);
        }
        return sum;
    });

    int legacyLambertIterations = 0;
    const double lambertBeforeMilliseconds = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        int iterations = 0;
        for (const double argument : lambertArguments) {
            sum += legacyLambertW(argument, iterations);
        }
        legacyLambertIterations = iterations;
        return sum;
    });
    const double lambertAfterMilliseconds = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (const double argument : lambertArguments) {
            sum += columnBiosphere::evaluatePrincipalLambertW(argument);
        }
        return sum;
    });

    const double hydrousBeforeMilliseconds = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (const double pressure : hydrousPressures) {
            const double saturationWeightPercent = 12.0 * std::pow(pressure, 0.60) + pressure;
            sum += 43.0 * std::pow(std::min(8.5, saturationWeightPercent), 0.75);
        }
        return sum;
    });
    const double hydrousAfterMilliseconds = medianBenchmarkMilliseconds(7, [&]() {
        double sum = 0.0;
        for (const double pressure : hydrousPressures) {
            sum += thermodynamics::evaluateMeltHydrousSolidusDepressionKelvin(8.5, pressure);
        }
        return sum;
    });

    std::printf("\n=== #878 CHEBYSHEV / TENSOR WARM-START L6 (40,962 samples) BENCHMARK ===\n");
    std::printf("  %-34s : %7.3f ms -> %7.3f ms (%5.2fx) [legacy avg iters=%.1f -> 1-2]\n",
                "H2O Boiling Point T_boil(P)", boilingBeforeMilliseconds, boilingAfterMilliseconds,
                boilingBeforeMilliseconds / std::max(boilingAfterMilliseconds, 1.0e-6),
                static_cast<double>(legacyBoilingIterations) / static_cast<double>(sampleCount));
    std::printf("  %-34s : %7.3f ms -> %7.3f ms (%5.2fx)\n", "Piecewise Chebyshev erf(z)",
                errorFunctionBeforeMilliseconds, errorFunctionAfterMilliseconds,
                errorFunctionBeforeMilliseconds / std::max(errorFunctionAfterMilliseconds, 1.0e-6));
    std::printf("  %-34s : %7.3f ms -> %7.3f ms (%5.2fx)\n", "H2O Watson Latent Heat L_v(T)", latentBeforeMilliseconds,
                latentAfterMilliseconds, latentBeforeMilliseconds / std::max(latentAfterMilliseconds, 1.0e-6));
    std::printf("  %-34s : %7.3f ms -> %7.3f ms (%5.2fx) [4 exp -> 1 exp]\n", "Athy 2D Porosity Compaction",
                athyBeforeMilliseconds, athyAfterMilliseconds,
                athyBeforeMilliseconds / std::max(athyAfterMilliseconds, 1.0e-6));
    std::printf("  %-34s : %7.3f ms -> %7.3f ms (%5.2fx) [legacy avg iters=%.1f -> 1.0]\n", "Principal Lambert W0(x)",
                lambertBeforeMilliseconds, lambertAfterMilliseconds,
                lambertBeforeMilliseconds / std::max(lambertAfterMilliseconds, 1.0e-6),
                static_cast<double>(legacyLambertIterations) / static_cast<double>(sampleCount));
    std::printf("  %-34s : %7.3f ms -> %7.3f ms (%5.2fx)\n", "Hydrous Solidus (P^0.60, X^0.75)",
                hydrousBeforeMilliseconds, hydrousAfterMilliseconds,
                hydrousBeforeMilliseconds / std::max(hydrousAfterMilliseconds, 1.0e-6));
    runChebyshevWarmStartCoupledBenchmarks(sampleCount);
    std::fflush(stdout);
    return 0;
}

} // namespace derivean::simulation::test
