// Nonlinear scalar & 2D tensor accuracy checks for boiling point, Watson latent heat, Athy porosity, and Lambert W0.
#include "SimulationTestSupport.hpp"

#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-biosphere/fn/EvaluateTerrestrialFloraLaws.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "column-stratigraphy/fn/HorizonConstituentBreakdown.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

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
}

} // namespace derivean::simulation::test
