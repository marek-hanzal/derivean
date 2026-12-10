#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

int runPostImpactCoolingTests() {
    using namespace postImpact;
    constexpr double daySeconds = 24.0 * 60.0 * 60.0;
    constexpr double thousandYearsSeconds = 1'000.0 * 365.25 * daySeconds;
    const auto evaluateConduction = [](double elapsedSeconds, std::uint32_t resolution = coolingSamplesPerDoubling,
                                       double emissivity = bareSurfaceEmissivity) {
        return evaluatePostImpactCooling(elapsedSeconds, resolution, emissivity, MantleConvection::Disabled);
    };
    const auto start = evaluateConduction(0.0);
    const auto oneDay = evaluateConduction(daySeconds);
    const auto hundredDays = evaluateConduction(100.0 * daySeconds);
    const auto solveStarted = std::chrono::steady_clock::now();
    const auto thousandYears = evaluateConduction(thousandYearsSeconds);
    const double solveMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - solveStarted).count();
    const auto refined = evaluateConduction(thousandYearsSeconds, 2U * coolingSamplesPerDoubling);
    const auto insulated = evaluateConduction(thousandYearsSeconds, coolingSamplesPerDoubling, 0.0);
    if (!start || !oneDay || !hundredDays || !thousandYears || !refined || !insulated) {
        std::puts("[FAIL] Post-impact cooling checkpoints");
        return 1;
    }

    int failures = 0;
    const auto require = [&](bool passed, const char* description) {
        std::printf("[%s] %s\n", passed ? "PASS" : "FAIL", description);
        failures += !passed;
    };
    const auto agrees = [](double actual, double expected, double relativeTolerance) {
        return std::abs(actual - expected) <= std::abs(expected) * relativeTolerance;
    };
    require(start->surfaceTemperatureKelvin == mantlePotentialTemperatureKelvin &&
                agrees(start->oneMeterTemperatureKelvin, samplePostImpactState(1.0)->temperatureKelvin, 1e-12) &&
                agrees(start->tenMetersTemperatureKelvin, samplePostImpactState(10.0)->temperatureKelvin, 1e-12) &&
                agrees(start->centerTemperatureKelvin, samplePostImpactState(surfaceRadiusMeters)->temperatureKelvin,
                       1e-12) &&
                start->storedEnergyLossJoules == 0.0 && start->radiatedEnergyJoules == 0.0 &&
                start->solidSurfaceDepthMeters == 0.0,
            "Post-impact cooling starts from the approved stratified profile");
    constexpr double stefanBoltzmannWattsPerSquareMeterKelvinFourth = 5.670374419e-8;
    const double expectedPower = 4.0 * std::numbers::pi * surfaceRadiusMeters * surfaceRadiusMeters *
                                 stefanBoltzmannWattsPerSquareMeterKelvinFourth *
                                 std::pow(mantlePotentialTemperatureKelvin, 4);
    require(agrees(start->radiatedPowerWatts, expectedPower, 1e-9),
            "The bare surface radiates according to Stefan–Boltzmann");
    require(oneDay->surfaceTemperatureKelvin < oneDay->oneMeterTemperatureKelvin &&
                oneDay->oneMeterTemperatureKelvin < oneDay->tenMetersTemperatureKelvin &&
                hundredDays->tenMetersTemperatureKelvin < oneDay->tenMetersTemperatureKelvin &&
                hundredDays->solidSurfaceDepthMeters > oneDay->solidSurfaceDepthMeters &&
                thousandYears->solidSurfaceDepthMeters > hundredDays->solidSurfaceDepthMeters &&
                std::abs(thousandYears->centerTemperatureKelvin - start->centerTemperatureKelvin) < 0.01,
            "Radiation cools and solidifies the outer shells before changing the deep interior");
    for (const auto* checkpoint : {&*oneDay, &*hundredDays, &*thousandYears, &*refined}) {
        require(agrees(checkpoint->mantleMassKilograms, mantleMassKilograms, 1e-13) &&
                    agrees(checkpoint->coreMassKilograms, coreMassKilograms, 1e-13) &&
                    agrees(checkpoint->storedEnergyLossJoules, checkpoint->radiatedEnergyJoules, 1e-10),
                "Post-impact shell inventories and the radiative energy ledger close");
    }
    require(insulated->radiatedEnergyJoules == 0.0 && insulated->radiatedPowerWatts == 0.0 &&
                std::abs(insulated->storedEnergyLossJoules) < thousandYears->radiatedEnergyJoules * 1e-10 &&
                insulated->surfaceTemperatureKelvin > thousandYears->surfaceTemperatureKelvin,
            "Internal conduction alone cannot remove heat from the planet");
    require(agrees(thousandYears->surfaceTemperatureKelvin, refined->surfaceTemperatureKelvin, 0.004) &&
                agrees(thousandYears->radiatedEnergyJoules, refined->radiatedEnergyJoules, 0.004) &&
                agrees(thousandYears->solidSurfaceDepthMeters, refined->solidSurfaceDepthMeters, 0.01),
            "The thousand-year surface temperature, emitted heat and solid depth converge under refinement");
    require(!evaluatePostImpactCooling(-1.0) && !evaluatePostImpactCooling(std::numeric_limits<double>::infinity()) &&
                !evaluatePostImpactCooling(0.0, 0U),
            "Post-impact cooling rejects invalid time and resolution");
    std::printf("Post-impact cooling | 1 d %.2f K / %.3f m | 100 d %.2f K / %.3f m | 1000 yr %.2f K / %.3f m"
                " (refined %.2f K / %.3f m, %.3f%% emitted difference) | solve %.2f ms\n",
                oneDay->surfaceTemperatureKelvin, oneDay->solidSurfaceDepthMeters,
                hundredDays->surfaceTemperatureKelvin, hundredDays->solidSurfaceDepthMeters,
                thousandYears->surfaceTemperatureKelvin, thousandYears->solidSurfaceDepthMeters,
                refined->surfaceTemperatureKelvin, refined->solidSurfaceDepthMeters,
                100.0 * (refined->radiatedEnergyJoules / thousandYears->radiatedEnergyJoules - 1.0), solveMilliseconds);
    return failures;
}

} // namespace derivean::simulation::test
