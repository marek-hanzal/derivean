#include "RadialCoolingTests.hpp"

#include "gravity/fn/ComputeHomogeneousSphereGravity.hpp"
#include "phase-change/fn/PhaseThermodynamics.hpp"
#include "radial-cooling/constant/ReferenceRadialProbe.hpp"
#include "radial-cooling/fn/EvaluateRadialCooling.hpp"
#include "thermal-convection/fn/ComputeConvectiveDiffusivity.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <numeric>

namespace derivean::simulation::test {

int runRadialCoolingTests() {
    using namespace radialCooling;
    constexpr auto convectingSphere = thermalSphere::referenceThermalSphere;
    auto sphere = convectingSphere;
    sphere.convection.reset();
    constexpr double oneDaySeconds = 86400.0;
    constexpr double oneHundredDaysSeconds = 100.0 * oneDaySeconds;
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
    constexpr double slope = phaseChange::computeLatentEnthalpySlopeRatio(
        convectingSphere.specificHeatCapacityJoulesPerKilogramKelvin, convectingSphere.phaseChange);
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

    const auto& convectionProperties = *convectingSphere.convection;
    const auto mixingDiffusivity = [&](double gradient, double length, double acceleration, double solidFraction = 0.0) {
        return thermalConvection::computeConvectiveDiffusivitySquareMetersPerSecond(
            gradient, length, acceleration, 3000.0, solidFraction, convectionProperties);
    };
    expect(mixingDiffusivity(0.0, 1.0, 5.0) == 0.0 && mixingDiffusivity(-10.0, 1.0, 5.0) == 0.0 &&
        mixingDiffusivity(10.0, 0.0, 5.0) == 0.0 && mixingDiffusivity(10.0, 1.0, 0.0) == 0.0 &&
        mixingDiffusivity(10.0, 1.0, 5.0, 0.60) == 0.0,
        "neutral and stable gradients, rigid material, zero mixing length, and zero gravity carry no convective heat");
    expect(std::abs(mixingDiffusivity(10.0, 0.01, 5.0) - 8.333333333333333e-10) < 1.0e-20 &&
        std::abs(mixingDiffusivity(10.0, 1.0, 5.0) - 5.590169943749474e-3) < 1.0e-14 &&
        mixingDiffusivity(10.0, 0.01, 5.0, 0.3) < mixingDiffusivity(10.0, 0.01, 5.0),
        "Bower viscous and inertial scaling with viscosity increasing as crystals accumulate");
    expect(std::abs(gravity::computeHomogeneousSphereGravityMetersPerSecondSquared(6'371'000.0, 3000.0) - 5.3435) < 0.0001,
        "gravity follows from model mass and radius");

    const auto initialConvection = run(convectingSphere, 0.0);
    const auto convectionDay = run(convectingSphere, oneDaySeconds);
    expect(initialConvection.convection.peakOutwardFluxWattsPerSquareMeter == 0.0 &&
        day.convection.peakOutwardFluxWattsPerSquareMeter == 0.0 &&
        convectionDay.surface.temperatureKelvin > day.surface.temperatureKelvin &&
        convectionDay.interior.meanTemperatureKelvin < day.interior.meanTemperatureKelvin &&
        convectionDay.interior.solidSurfaceDepthMeters < day.interior.solidSurfaceDepthMeters &&
        convectionDay.convection.peakFluxDepthMeters > 0.0 && convectionDay.convection.peakOutwardFluxWattsPerSquareMeter > 0.0,
        "convection takes heat from the interior and delays full surface solidification");

    constexpr std::array convectionDurations{oneDaySeconds, oneHundredDaysSeconds, oneThousandJulianYearsSeconds};
    for (double durationSeconds : convectionDurations) {
        const auto state = run(convectingSphere, durationSeconds);
        const auto refined = run(convectingSphere, durationSeconds, 32U);
        expect(std::abs(state.interiorEnergyLossJoulesPerSquareMeter / state.surface.emittedEnergyJoulesPerSquareMeter - 1.0) < 2.0e-9,
            "convection transfers heat internally without adding or removing it from the sphere");
        expect(std::abs(state.surface.temperatureKelvin / refined.surface.temperatureKelvin - 1.0) < 0.004 &&
            std::abs(state.surface.emittedEnergyJoulesPerSquareMeter / refined.surface.emittedEnergyJoulesPerSquareMeter - 1.0) < 0.004 &&
            std::abs(state.interior.solidSurfaceDepthMeters - refined.interior.solidSurfaceDepthMeters) < 0.0004,
            "convection refinement agrees within 0.4% on surface temperature and energy, and within 0.4 mm on the solid depth");
    }
    const auto twoThousandYears = run(convectingSphere, 2.0 * oneThousandJulianYearsSeconds);
    expect(twoThousandYears.surfaceMeltFraction == 0.0 && twoThousandYears.interior.solidSurfaceDepthMeters > 0.0 &&
        twoThousandYears.convection.peakFluxDepthMeters > twoThousandYears.interior.solidSurfaceDepthMeters &&
        twoThousandYears.convection.peakOutwardFluxWattsPerSquareMeter > 0.0,
        "liquid continues to carry heat under the rigid surface when consecutive large jumps cool the exterior");
    return failures;
}

} // namespace derivean::simulation::test
