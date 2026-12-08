#include "RadialCoolingTests.hpp"

#include "radial-cooling/constant/ReferenceRadialProbe.hpp"
#include "radial-cooling/fn/EvaluateRadialCooling.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::simulation::test {

int runRadialCoolingTests() {
    using namespace radialCooling;
    constexpr auto sphere = thermalSphere::referenceThermalSphere;
    constexpr double tenJulianYearsSeconds = 315'576'000.0;
    constexpr double oneThousandJulianYearsSeconds = 31'557'600'000.0;

    int failures = 0;
    const auto expect = [&](bool passed, const char* message) {
        if (!passed) {
            std::fprintf(stderr, "Radial cooling: %s\n", message);
            ++failures;
        }
    };
    constexpr std::array durationsSeconds{86400.0, tenJulianYearsSeconds, oneThousandJulianYearsSeconds};
    for (double durationSeconds : durationsSeconds) {
        const auto state = evaluateRadialCooling(sphere, durationSeconds, referenceInteriorProbeDepthMeters);
        const auto refined = evaluateRadialCooling(sphere, durationSeconds, referenceInteriorProbeDepthMeters, 32U);
        expect(state.surface.temperatureKelvin < state.interior.sampledTemperatureKelvin &&
            state.interior.sampledTemperatureKelvin <= state.interior.centerTemperatureKelvin &&
            state.interior.centerTemperatureKelvin == sphere.initialTemperatureKelvin, "cold surface and hot center");
        expect(std::abs(state.interiorEnergyLossJoulesPerSquareMeter / state.surface.emittedEnergyJoulesPerSquareMeter - 1.0) < 2.0e-9,
            "sensible energy removed from individually integrated shells equals the independently summed boundary loss");
        expect(std::abs(state.surface.temperatureKelvin / refined.surface.temperatureKelvin - 1.0) < 0.004 &&
            std::abs(state.interior.sampledTemperatureKelvin / refined.interior.sampledTemperatureKelvin - 1.0) < 0.004 &&
            std::abs(state.surface.emittedEnergyJoulesPerSquareMeter / refined.surface.emittedEnergyJoulesPerSquareMeter - 1.0) < 0.004,
            "surface, subsurface and lost energy converge within 0.4 percent when doubling spatial and temporal resolution");
    }

    auto insulated = sphere;
    insulated.emissivity = 0.0;
    const auto noFlux = evaluateRadialCooling(insulated, oneThousandJulianYearsSeconds, referenceInteriorProbeDepthMeters);
    expect(noFlux.surface.emittedEnergyJoulesPerSquareMeter == 0.0 &&
        noFlux.interiorEnergyLossJoulesPerSquareMeter == 0.0 &&
        noFlux.surface.temperatureKelvin == sphere.initialTemperatureKelvin, "insulated sphere retains its initial state");

    // Carslaw and Jaeger constant-flux solution for the half-space. At this early time
    // curvature is negligible. The true cooling is bracketed by the initial and final flux.
    constexpr double shortDurationSeconds = 1.0e-4;
    const auto initial = evaluateRadialCooling(sphere, 0.0, 0.0);
    const auto early = evaluateRadialCooling(sphere, shortDurationSeconds, 0.0, 128U);
    const double constantFluxTemperatureResponse = 2.0 * std::sqrt(shortDurationSeconds / (std::numbers::pi *
        sphere.thermalConductivityWattsPerMeterKelvin * sphere.densityKilogramsPerCubicMeter *
        sphere.specificHeatCapacityJoulesPerKilogramKelvin));
    const double surfaceDropKelvin = sphere.initialTemperatureKelvin - early.surface.temperatureKelvin;
    expect(surfaceDropKelvin > constantFluxTemperatureResponse * early.surface.radiativeFluxWattsPerSquareMeter &&
        surfaceDropKelvin < constantFluxTemperatureResponse * initial.surface.radiativeFluxWattsPerSquareMeter,
        "early surface temperature lies between independent constant-flux heat equation solutions");
    return failures;
}

} // namespace derivean::simulation::test
