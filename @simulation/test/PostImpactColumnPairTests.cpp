#include "post-impact-column-pair/constant/PostImpactColumnWidth.hpp"
#include "post-impact-column-pair/fn/EvaluatePostImpactColumnPair.hpp"
#include "post-impact-relief/constant/PostImpactPhaseDensity.hpp"
#include "post-impact-relief/fn/MeasurePostImpactVolumeChange.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

int runPostImpactColumnPairTests() {
    using namespace postImpact;
    constexpr double hundredDays = 100.0 * 86400.0;
    const auto start = evaluatePostImpactColumnPair(0.0, MantleConvection::Disabled);
    const auto symmetric = evaluatePostImpactColumnPair(hundredDays, MantleConvection::Enabled);
    const auto radial = evaluatePostImpactCooling(hundredDays);
    const auto began = std::chrono::steady_clock::now();
    const auto asymmetric = evaluatePostImpactColumnPair(hundredDays, MantleConvection::Disabled);
    const double measuredMilliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - began).count();
    const auto refined = evaluatePostImpactColumnPair(hundredDays, MantleConvection::Disabled, 2U * coolingSamplesPerDoubling);
    const auto thousandYears = evaluatePostImpactColumnPair(1000.0 * 365.25 * 86400.0, MantleConvection::Disabled);
    if (!start || !symmetric || !radial || !asymmetric || !refined || !thousandYears) {
        std::fprintf(stderr, "[post-impact-columns] Could not evaluate all comparison checkpoints.\n");
        return 1;
    }
    const bool sameStart = start->west.surfaceTemperatureKelvin == mantlePotentialTemperatureKelvin &&
        start->west.surfaceTemperatureKelvin == start->east.surfaceTemperatureKelvin && start->westToEastJoulesPerSquareMeter == 0.0;
    const bool symmetry = symmetric->west.surfaceTemperatureKelvin == symmetric->east.surfaceTemperatureKelvin &&
        symmetric->west.surfaceTemperatureKelvin == radial->surfaceTemperatureKelvin &&
        symmetric->west.solidDepthMeters == radial->solidSurfaceDepthMeters && symmetric->westToEastJoulesPerSquareMeter == 0.0;
    // The colder eastern skin traps more heat at depth. Its net lateral transfer feeds the convection side.
    const bool phaseContrast = asymmetric->west.surfaceTemperatureKelvin > asymmetric->east.surfaceTemperatureKelvin &&
        asymmetric->east.solidDepthMeters > asymmetric->west.solidDepthMeters && asymmetric->westToEastJoulesPerSquareMeter < 0.0;
    const double westResidual = asymmetric->west.storedEnergyLossJoulesPerSquareMeter -
        asymmetric->west.radiatedEnergyJoulesPerSquareMeter - asymmetric->westToEastJoulesPerSquareMeter;
    const double eastResidual = asymmetric->east.storedEnergyLossJoulesPerSquareMeter -
        asymmetric->east.radiatedEnergyJoulesPerSquareMeter + asymmetric->westToEastJoulesPerSquareMeter;
    const double radiated = asymmetric->west.radiatedEnergyJoulesPerSquareMeter + asymmetric->east.radiatedEnergyJoulesPerSquareMeter;
    const bool closes = std::abs(westResidual) + std::abs(eastResidual) < 1e-10 * radiated;
    const bool converges = std::abs(asymmetric->east.solidDepthMeters - refined->east.solidDepthMeters) <
            0.05 * refined->east.solidDepthMeters &&
        std::abs(asymmetric->west.surfaceTemperatureKelvin - refined->west.surfaceTemperatureKelvin) <
            0.02 * refined->west.surfaceTemperatureKelvin;
    constexpr double massKilograms = mantleDensityKilogramsPerCubicMeter;
    const double halfSolidChange = volumeChangeFromSolidificationCubicMeters(
        massKilograms, 0.5, mantleDensityKilogramsPerCubicMeter, mantleSolidDensityKilogramsPerCubicMeter);
    const double solidVolume = 0.5 + halfSolidChange;
    const bool volumeConservesMass = std::abs(0.5 * mantleDensityKilogramsPerCubicMeter +
        solidVolume * mantleSolidDensityKilogramsPerCubicMeter - massKilograms) < 1e-10;
    const bool reliefFromPhase = start->west.volumeChangeCubicMetersPerSquareMeter == 0.0 &&
        start->east.volumeChangeCubicMetersPerSquareMeter == 0.0 &&
        symmetric->east.volumeChangeCubicMetersPerSquareMeter == radial->volumeChangeCubicMetersPerSquareMeter &&
        asymmetric->east.volumeChangeCubicMetersPerSquareMeter < asymmetric->west.volumeChangeCubicMetersPerSquareMeter &&
        thousandYears->east.volumeChangeCubicMetersPerSquareMeter < thousandYears->west.volumeChangeCubicMetersPerSquareMeter &&
        std::abs(asymmetric->east.volumeChangeCubicMetersPerSquareMeter - refined->east.volumeChangeCubicMetersPerSquareMeter) <
            0.05 * std::abs(refined->east.volumeChangeCubicMetersPerSquareMeter);
    const bool passed = sameStart && symmetry && phaseContrast && closes && converges && volumeConservesMass && reliefFromPhase;
    std::printf("[post-impact-columns] %s | start %d, symmetry %d, phase %d, energy %d, refinement %d\n",
        passed ? "PASS" : "FAIL", sameStart, symmetry, phaseContrast, closes, converges);
    std::printf("[post-impact-columns] %.1f m columns, 100 d west/east %.2f/%.2f K, %.5f/%.5f m solid, lateral %.4e J/m^2, "
        "west/east residual %.3e/%.3e J/m^2, refined east depth %.5f m, %.2f ms\n", postImpactColumnWidthMeters,
        asymmetric->west.surfaceTemperatureKelvin, asymmetric->east.surfaceTemperatureKelvin,
        asymmetric->west.solidDepthMeters, asymmetric->east.solidDepthMeters, asymmetric->westToEastJoulesPerSquareMeter,
        westResidual, eastResidual, refined->east.solidDepthMeters, measuredMilliseconds);
    std::printf("[post-impact-columns] Volume brings no mass drift %d, contraction %d | west/east %.5f/%.5f m at 100 d, %.5f/%.5f m at 1000 yr.\n",
        volumeConservesMass, reliefFromPhase, asymmetric->west.volumeChangeCubicMetersPerSquareMeter,
        asymmetric->east.volumeChangeCubicMetersPerSquareMeter, thousandYears->west.volumeChangeCubicMetersPerSquareMeter,
        thousandYears->east.volumeChangeCubicMetersPerSquareMeter);
    return passed ? 0 : 1;
}

} // namespace derivean::simulation::test
