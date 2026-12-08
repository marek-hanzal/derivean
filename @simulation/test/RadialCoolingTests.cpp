#include "RadialCoolingTests.hpp"

#include "phase-change/fn/PhaseThermodynamics.hpp"
#include "radial-cooling/constant/ReferenceRadialProbe.hpp"
#include "radial-cooling/fn/EvaluateRadialCooling.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <numeric>

namespace derivean::simulation::test {

int runRadialCoolingTests() {
    using namespace radialCooling;
    constexpr auto sphere = thermalSphere::referenceThermalSphere;
    constexpr double oneDaySeconds = 86400.0;
    constexpr double tenJulianYearsSeconds = 315'576'000.0;
    constexpr double oneThousandJulianYearsSeconds = 31'557'600'000.0;

    int failures = 0;
    const auto expect = [&](bool passed, const char* message) {
        if (!passed) {
            std::fprintf(stderr, "Radial cooling: %s\n", message);
            ++failures;
        }
    };
    const auto run = [&](const auto& properties, double seconds, std::uint32_t samplesPerDoubling = 16U) {
        const auto state = evaluateRadialCooling(properties, seconds, referenceInteriorProbeDepthMeters, samplesPerDoubling);
        expect(state.has_value(), "radial step converges");
        return state.value_or(RadialCoolingState{});
    };

    // Katz et al. (2003) Table 2 endpoints at zero pressure and Monteux et al. (2016) Table 1 fusion enthalpy.
    constexpr double solidusKelvin = 1358.85;
    constexpr double liquidusKelvin = 2053.15;
    constexpr double midpointKelvin = std::midpoint(solidusKelvin, liquidusKelvin);
    constexpr double slope = phaseChange::computeLatentEnthalpySlopeRatio(sphere.specificHeatCapacityJoulesPerKilogramKelvin,
        sphere.phaseChange);
    expect(phaseChange::computeMeltFraction(solidusKelvin, sphere.phaseChange) == 0.0 &&
        std::abs(phaseChange::computeMeltFraction(midpointKelvin, sphere.phaseChange) - 0.5) < 1.0e-12 &&
        phaseChange::computeMeltFraction(liquidusKelvin, sphere.phaseChange) == 1.0,
        "dry peridotite reference endpoints and linear melt fraction");
    const double fullFusion = phaseChange::computeLatentEnthalpyLossEquivalentKelvin(liquidusKelvin,
        liquidusKelvin - solidusKelvin, slope, sphere.phaseChange) * sphere.specificHeatCapacityJoulesPerKilogramKelvin;
    expect(std::abs(fullFusion - 400'000.0) < 1.0e-8, "one kilogram releases the full reference latent heat on solidification");

    const auto initial = run(sphere, 0.0);
    expect(initial.surfaceMeltFraction == 1.0 && initial.interior.sampledMeltFraction == 1.0 &&
        initial.interior.solidSurfaceDepthMeters == 0.0, "initially molten at surface and probe");
    const auto partial = run(sphere, 60.0);
    expect(partial.surfaceMeltFraction > 0.0 && partial.surfaceMeltFraction < 1.0 &&
        partial.interior.solidSurfaceDepthMeters == 0.0, "partly molten surface before the solid layer forms");

    auto conductionOnly = sphere;
    conductionOnly.phaseChange.fusionEnthalpyJoulesPerKilogram = 0.0;
    const auto noFusion = run(conductionOnly, oneDaySeconds);
    const auto day = run(sphere, oneDaySeconds);
    expect(day.surface.temperatureKelvin > noFusion.surface.temperatureKelvin &&
        day.surface.emittedEnergyJoulesPerSquareMeter > noFusion.surface.emittedEnergyJoulesPerSquareMeter &&
        day.surfaceMeltFraction == 0.0 && day.interior.sampledMeltFraction == 1.0 &&
        day.interior.solidSurfaceDepthMeters > 0.0 && day.interior.solidSurfaceDepthMeters < referenceInteriorProbeDepthMeters,
        "released latent heat changes both surface temperature and energy loss as the outer layer solidifies");
    const double sensibleCapacity = sphere.densityKilogramsPerCubicMeter * sphere.radiusMeters *
        sphere.specificHeatCapacityJoulesPerKilogramKelvin / 3.0;
    expect(std::abs(day.initialEnergyJoulesPerSquareMeter / sensibleCapacity - 4400.0) < 1.0e-10 &&
        day.interiorEnergyLossJoulesPerSquareMeter > (sphere.initialTemperatureKelvin - day.interior.meanTemperatureKelvin) *
            sensibleCapacity, "initial inventory includes fusion heat and mean temperature measures sensible heat only");

    constexpr std::array durationsSeconds{oneDaySeconds, tenJulianYearsSeconds, oneThousandJulianYearsSeconds};
    for (double durationSeconds : durationsSeconds) {
        const auto state = run(sphere, durationSeconds);
        const auto refined = run(sphere, durationSeconds, 32U);
        expect(state.surface.temperatureKelvin < state.interior.sampledTemperatureKelvin &&
            state.interior.sampledTemperatureKelvin <= state.interior.centerTemperatureKelvin &&
            state.interior.centerTemperatureKelvin == sphere.initialTemperatureKelvin, "cold surface and hot center");
        expect(std::abs(state.interiorEnergyLossJoulesPerSquareMeter / state.surface.emittedEnergyJoulesPerSquareMeter - 1.0) < 2.0e-9,
            "sensible and latent energy removed from individually integrated shells equals the independently summed boundary loss");
        expect(std::abs(state.surface.temperatureKelvin / refined.surface.temperatureKelvin - 1.0) < 0.004 &&
            std::abs(state.interior.sampledTemperatureKelvin / refined.interior.sampledTemperatureKelvin - 1.0) < 0.004 &&
            std::abs(state.surface.emittedEnergyJoulesPerSquareMeter / refined.surface.emittedEnergyJoulesPerSquareMeter - 1.0) < 0.004 &&
            std::abs(state.interior.solidSurfaceDepthMeters / refined.interior.solidSurfaceDepthMeters - 1.0) < 0.01,
            "doubling resolution changes temperatures and emitted energy within 0.4%, solid-layer depth within 1%");
    }

    auto insulated = sphere;
    insulated.emissivity = 0.0;
    const auto noFlux = run(insulated, oneThousandJulianYearsSeconds);
    expect(noFlux.surface.emittedEnergyJoulesPerSquareMeter == 0.0 &&
        noFlux.interiorEnergyLossJoulesPerSquareMeter == 0.0 && noFlux.surfaceMeltFraction == 1.0 &&
        noFlux.surface.temperatureKelvin == sphere.initialTemperatureKelvin, "insulated sphere retains its initial state");

    // Carslaw and Jaeger constant-flux solution for the half-space before phase change begins.
    constexpr double shortDurationSeconds = 1.0e-4;
    const auto early = run(sphere, shortDurationSeconds, 128U);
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
