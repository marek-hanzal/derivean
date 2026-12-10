#include "mixture-cooling/fn/BuildMixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"
#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

namespace {

[[nodiscard]] bool verifyImplicitConvectiveFace(double conductivity, double expectedTransfer) {
    using namespace postImpact;
    using namespace mixtureRadialCooling;
    constexpr double adiabaticRiseRatio = 0.1;
    constexpr double convectiveConductivity = 1.0;
    constexpr double heatCapacity = mantleSpecificHeatJoulesPerKilogramKelvin;
    constexpr double latentHeat = phaseChange::dryPeridotitePhaseChange.fusionEnthalpyJoulesPerKilogram;
    constexpr std::array constituents{
        mixtureCooling::MixtureConstituent{1.0, coolingMaterials[0]},
        mixtureCooling::MixtureConstituent{0.0, coolingMaterials[1]},
    };
    const auto initializeShell = [&](double temperatureKelvin) {
        return MixtureCoolingShell{
            .initialEnthalpyJoulesPerSquareMeter = heatCapacity * temperatureKelvin + latentHeat,
            .constituentsPerSquareMeter = constituents,
            .equilibrium = {temperatureKelvin, 1.0, 1.0 / heatCapacity, 0},
        };
    };
    std::array shells{initializeShell(3000.0), initializeShell(3400.0)};
    shells[0].inwardConductanceWattsPerSquareMeterKelvin = conductivity;
    shells[0].inwardConvectiveConductanceWattsPerSquareMeterKelvin = convectiveConductivity;
    shells[0].inwardAdiabaticTemperatureRiseRatio = adiabaticRiseRatio;
    std::array<MixtureCoolingIteration, 2> iteration{};
    const auto table = mixtureCooling::buildMixtureEnthalpyTable(coolingMaterials, 0.0);
    return table && advanceMixtureRadialCooling(*table, shells, iteration, 0.0, 0.0, 100.0) &&
           std::abs(shells[0].enthalpyChangeJoulesPerSquareMeter - expectedTransfer) < 1e-8 &&
           std::abs(shells[1].enthalpyChangeJoulesPerSquareMeter + expectedTransfer) < 1e-8;
}

} // namespace

int runPostImpactConvectionTests() {
    using namespace postImpact;
    int failures = 0;
    const auto require = [&](bool passed, const char* description) {
        std::printf("[%s] %s\n", passed ? "PASS" : "FAIL", description);
        failures += !passed;
    };

    // The pair is insulated. A change of Q raises the outer temperature by Q/C
    // and lowers the inner temperature by Q/C. The adiabatic threshold scales with the outer temperature.
    const double buoyantTransfer = 100.0 * (3400.0 - 1.1 * 3000.0) / (1.0 + 100.0 * 2.1 / 1000.0);
    require(verifyImplicitConvectiveFace(0.0, buoyantTransfer),
            "An unstable face advances buoyant heat with equal and opposite transfers");
    // Strong conduction brings the final face below its adiabatic threshold even though it started above.
    const double conductiveTransfer = 100.0 * 100.0 * (3400.0 - 3000.0) / (1.0 + 100.0 * 100.0 * 2.0 / 1000.0);
    require(verifyImplicitConvectiveFace(100.0, conductiveTransfer),
            "An accepted stable face has no convective backflow");

    constexpr double daySeconds = 86400.0;
    constexpr double hundredDaysSeconds = 100.0 * daySeconds;
    constexpr double thousandYearsSeconds = 1000.0 * 365.25 * daySeconds;
    const auto initial = evaluatePostImpactCooling(0.0);
    const auto firstDay = evaluatePostImpactCooling(daySeconds);
    const auto hundredDays = evaluatePostImpactCooling(hundredDaysSeconds);
    const auto conductive = evaluatePostImpactCooling(hundredDaysSeconds, coolingSamplesPerDoubling,
                                                      bareSurfaceEmissivity, MantleConvection::Disabled);
    const auto started = std::chrono::steady_clock::now();
    const auto thousandYears = evaluatePostImpactCooling(thousandYearsSeconds);
    const double milliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    const auto refined = evaluatePostImpactCooling(thousandYearsSeconds, 2U * coolingSamplesPerDoubling);
    if (!initial || !firstDay || !hundredDays || !conductive || !thousandYears || !refined) {
        std::printf("[FAIL] Mantle convection checkpoints: initial %d, first day %d, hundred days %d, thousand years "
                    "%d, refined %d\n",
                    initial.has_value(), firstDay.has_value(), hundredDays.has_value(), thousandYears.has_value(),
                    refined.has_value());
        return failures + 1;
    }
    const auto insulatedStart = std::chrono::steady_clock::now();
    const auto insulated =
        evaluatePostImpactCooling(thousandYearsSeconds, coolingSamplesPerDoubling, 0.0, MantleConvection::Enabled);
    const double insulatedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - insulatedStart).count();
    require(insulated && insulated->radiatedEnergyJoules == 0.0 && insulated->peakMantleConvectivePowerWatts > 0.0 &&
                insulated->mantleMassKilograms == initial->mantleMassKilograms &&
                insulated->coreMassKilograms == initial->coreMassKilograms &&
                std::abs(insulated->storedEnergyLossJoules) < hundredDays->radiatedEnergyJoules * 1.0e-10,
            "An insulated mantle advances one thousand years with convection and without changing total energy");
    if (insulated) {
        std::printf("Insulated post-impact convection | 1000 yr in %.2f ms, net loss %.4e J\n", insulatedMilliseconds,
                    insulated->storedEnergyLossJoules);
    }
    require(initial->peakMantleConvectivePowerWatts == 0.0, "The approved mantle adiabat is neutral at year zero");
    require(firstDay->peakMantleConvectivePowerWatts > 0.0 && hundredDays->peakMantleConvectivePowerWatts > 0.0 &&
                conductive->peakMantleConvectivePowerWatts == 0.0 &&
                hundredDays->radiatedEnergyJoules > conductive->radiatedEnergyJoules,
            "Cooling drives sustained outward convection and it changes the heat reaching space");
    for (const auto* state : {&*firstDay, &*hundredDays, &*thousandYears, &*refined}) {
        require(std::abs(state->mantleMassKilograms - initial->mantleMassKilograms) <
                        1e-13 * initial->mantleMassKilograms &&
                    std::abs(state->coreMassKilograms - initial->coreMassKilograms) <
                        1e-13 * initial->coreMassKilograms &&
                    std::abs(state->storedEnergyLossJoules - state->radiatedEnergyJoules) <
                        1e-10 * state->radiatedEnergyJoules,
                "The mantle convection run closes both constituent inventories and the enthalpy ledger");
    }
    require(std::abs(thousandYears->surfaceTemperatureKelvin - refined->surfaceTemperatureKelvin) <
                    0.02 * refined->surfaceTemperatureKelvin &&
                std::abs(thousandYears->radiatedEnergyJoules - refined->radiatedEnergyJoules) <
                    0.002 * refined->radiatedEnergyJoules,
            "The thousand-year temperature and cumulative heat converge when spatial and temporal resolution double");
    const auto millionYears = evaluatePostImpactCooling(1000.0 * thousandYearsSeconds);
    require(millionYears && millionYears->surfaceTemperatureKelvin < thousandYears->surfaceTemperatureKelvin &&
                millionYears->radiatedEnergyJoules > thousandYears->radiatedEnergyJoules &&
                std::abs(millionYears->storedEnergyLossJoules - millionYears->radiatedEnergyJoules) <
                    1e-10 * millionYears->radiatedEnergyJoules,
            "An implicit radiating column cools one million years with a closed energy ledger");
    require(thousandYears->solidSurfaceDepthMeters > 0.0 && refined->solidSurfaceDepthMeters > 0.0,
            "Both convective grids resolve a solid surface crossing by one thousand years");
    std::printf("Post-impact convection | peak W: %.4e at 1 d / %.4e at 100 d / %.4e at 1000 yr | "
                "100 d surface %.2f K (conduction %.2f K) | 1000 yr surface %.2f/%.2f K, solid depth %.4e/%.4e m, "
                "emitted %.4e/%.4e J, peak %.4e/%.4e W | %.2f ms\n",
                firstDay->peakMantleConvectivePowerWatts, hundredDays->peakMantleConvectivePowerWatts,
                thousandYears->peakMantleConvectivePowerWatts, hundredDays->surfaceTemperatureKelvin,
                conductive->surfaceTemperatureKelvin, thousandYears->surfaceTemperatureKelvin,
                refined->surfaceTemperatureKelvin, thousandYears->solidSurfaceDepthMeters,
                refined->solidSurfaceDepthMeters, thousandYears->radiatedEnergyJoules, refined->radiatedEnergyJoules,
                thousandYears->peakMantleConvectivePowerWatts, refined->peakMantleConvectivePowerWatts, milliseconds);
    return failures;
}

} // namespace derivean::simulation::test
