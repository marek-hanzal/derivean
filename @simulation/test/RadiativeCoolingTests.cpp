#include "RadiativeCoolingTests.hpp"

#include "radiating-surface/fn/SolveRadiatingSurfaceTemperature.hpp"
#include "radiative-cooling/fn/EvaluateRadiativeCooling.hpp"
#include "thermal-sphere/fn/BuildSphericalThermalReservoir.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

int runRadiativeCoolingTests() {
    using namespace radiativeCooling;
    // CODATA sigma computed independently from the exact SI constants (NIST SP 959).
    constexpr double sigma = 5.6703744191844294e-8;
    constexpr double heatCapacity = 8.0e9;
    constexpr double initialTemperature = 2000.0;
    constexpr double emissivity = 0.8;
    constexpr ThermalReservoir reservoir{heatCapacity * initialTemperature, heatCapacity, emissivity};
    const double initialFlux = emissivity * sigma * std::pow(initialTemperature, 4);
    // Halving T increases 1/T^3 by a factor of eight.
    const double halfTemperatureDuration = 7.0 * reservoir.initialEnergyJoulesPerSquareMeter / (3.0 * initialFlux);
    const auto halfway = evaluateRadiativeCooling(reservoir, halfTemperatureDuration);
    const auto initial = evaluateRadiativeCooling(reservoir, 0.0);
    const auto shortStep = evaluateRadiativeCooling(reservoir, 1.0 / 60.0);
    const ThermalReservoir secondInterval{halfway.storedEnergyJoulesPerSquareMeter, heatCapacity, emissivity};
    const auto twoIntervals = evaluateRadiativeCooling(secondInterval, halfTemperatureDuration);
    const auto fullInterval = evaluateRadiativeCooling(reservoir, 2.0 * halfTemperatureDuration);
    const auto noEmission = evaluateRadiativeCooling({reservoir.initialEnergyJoulesPerSquareMeter, heatCapacity, 0.0},
        halfTemperatureDuration);
    const auto zeroEnergy = evaluateRadiativeCooling({0.0, heatCapacity, emissivity}, halfTemperatureDuration);

    int failures = 0;
    const auto expect = [&](bool passed, const char* message) {
        if (!passed) {
            std::fprintf(stderr, "Radiative cooling: %s\n", message);
            ++failures;
        }
    };
    const double invalid = std::numeric_limits<double>::quiet_NaN();
    const auto solve = radiatingSurface::solveRadiatingSurfaceTemperature;
    expect(!solve(invalid, 1.0, 1.0) && !solve(1000.0, invalid, 1.0) && !solve(1000.0, 1.0, invalid) &&
        !solve(invalid, 0.0, 0.0) && solve(1000.0, 0.0, 1.0) == 1000.0,
        "radiating surface rejects non-finite inputs, including at a disabled boundary");
    constexpr double largeTemperatureKelvin = 1.0e100;
    const auto strongBoundary = solve(largeTemperatureKelvin, 1.0, emissivity);
    expect(strongBoundary && std::abs((*strongBoundary + emissivity * sigma * std::pow(*strongBoundary, 4.0)) /
        largeTemperatureKelvin - 1.0) < 1e-10,
        "an overheated initial bracket falls back safely and still closes the radiative balance");
    // This covers the significant digits of the stored SI constant plus FP64 evaluation roundoff.
    expect(std::abs(halfway.temperatureKelvin / 1000.0 - 1.0) < 2.0e-11, "analytic half temperature");
    expect(std::abs(halfway.radiativeFluxWattsPerSquareMeter / (initialFlux / 16.0) - 1.0) < 1.0e-10,
        "outgoing flux drops by sixteen when temperature halves");
    expect(initial.storedEnergyJoulesPerSquareMeter == reservoir.initialEnergyJoulesPerSquareMeter &&
        initial.emittedEnergyJoulesPerSquareMeter == 0.0, "initial energy has no emissions");
    expect(std::abs(shortStep.emittedEnergyJoulesPerSquareMeter / (initialFlux / 60.0) - 1.0) < 1.0e-8,
        "short interval retains the small radiative transfer within the expected variation of initial flux");
    expect(std::abs((halfway.storedEnergyJoulesPerSquareMeter + halfway.emittedEnergyJoulesPerSquareMeter) /
        reservoir.initialEnergyJoulesPerSquareMeter - 1.0) < 1.0e-15, "energy balance to FP64 roundoff");
    expect(std::abs(twoIntervals.temperatureKelvin / fullInterval.temperatureKelvin - 1.0) < 1.0e-15 &&
        std::abs((halfway.emittedEnergyJoulesPerSquareMeter + twoIntervals.emittedEnergyJoulesPerSquareMeter) /
            fullInterval.emittedEnergyJoulesPerSquareMeter - 1.0) < 1.0e-15,
        "split time has the same state and cumulative emissions");
    expect(noEmission.temperatureKelvin == initialTemperature && noEmission.emittedEnergyJoulesPerSquareMeter == 0.0 &&
        zeroEnergy.temperatureKelvin == 0.0 && zeroEnergy.radiativeFluxWattsPerSquareMeter == 0.0,
        "zero-emissivity and zero-temperature equilibria");
    using namespace thermalSphere;
    const auto smallSphere = buildSphericalThermalReservoir({3.0, 2.0, 3.0, initialTemperature, emissivity});
    const auto largeSphere = buildSphericalThermalReservoir({6.0, 2.0, 3.0, initialTemperature, emissivity});
    // A three-metre sphere has volume and area of 36 pi in their respective SI units.
    expect(std::abs(smallSphere.massKilograms / (72.0 * std::numbers::pi) - 1.0) < 1.0e-15 &&
        std::abs(smallSphere.radiatingAreaSquareMeters / (36.0 * std::numbers::pi) - 1.0) < 1.0e-15 &&
        smallSphere.surfaceEnergyBudget.heatCapacityJoulesPerSquareMeterKelvin == 6.0,
        "thermal inventory follows volume and radiating power follows area");
    const auto smallAfterCooling = evaluateRadiativeCooling(smallSphere.surfaceEnergyBudget, 1.0);
    const auto largeAfterCooling = evaluateRadiativeCooling(largeSphere.surfaceEnergyBudget, 2.0);
    expect(std::abs(smallAfterCooling.temperatureKelvin / largeAfterCooling.temperatureKelvin - 1.0) < 1.0e-15,
        "doubling radius doubles the interval required to reach the same temperature");
    return failures;
}

} // namespace derivean::simulation::test
