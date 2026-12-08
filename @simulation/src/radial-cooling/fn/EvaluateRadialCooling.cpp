#include "radial-cooling/fn/EvaluateRadialCooling.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "radial-cooling/fn/AdvanceRadialCooling.hpp"
#include "radial-cooling/fn/BuildRadialShells.hpp"
#include "thermal-sphere/fn/BuildSphericalThermalReservoir.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::radialCooling {

namespace {

double sampleInteriorDrop(
    std::span<const RadialThermalShell> shells,
    double surfaceDropKelvin,
    double depthMeters
) {
    const auto inner = std::ranges::upper_bound(shells, depthMeters, {}, &RadialThermalShell::midpointDepthMeters);
    if (inner == shells.end()) {
        return shells.back().temperatureDropKelvin;
    }
    if (inner == shells.begin()) {
        return std::lerp(surfaceDropKelvin, inner->temperatureDropKelvin, depthMeters / inner->midpointDepthMeters);
    }
    const auto& outer = *(inner - 1);
    return std::lerp(outer.temperatureDropKelvin, inner->temperatureDropKelvin,
        (depthMeters - outer.midpointDepthMeters) / (inner->midpointDepthMeters - outer.midpointDepthMeters)
    );
}

} // namespace

RadialCoolingState evaluateRadialCooling(
    const thermalSphere::ThermalSphereProperties& sphere,
    double elapsedSeconds,
    double observationDepthMeters,
    std::uint32_t samplesPerDoubling
) {
    const auto inventory = thermalSphere::buildSphericalThermalReservoir(sphere);
    const double initialEnergy = inventory.surfaceEnergyBudget.initialEnergyJoulesPerSquareMeter;
    const double initialTemperature = sphere.initialTemperatureKelvin;
    double surfaceTemperature = initialTemperature;
    double radiativeFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(sphere.emissivity, initialTemperature, 0.0);
    if (elapsedSeconds == 0.0 || radiativeFlux == 0.0) {
        return {
            {initialTemperature, initialEnergy, 0.0, radiativeFlux},
            {observationDepthMeters, initialTemperature, initialTemperature, initialTemperature},
            0.0,
        };
    }

    // Match the near-boundary resolution to the initial differential radiation resistance, k / (4 epsilon sigma T^3).
    const double radiationLengthMeters = sphere.thermalConductivityWattsPerMeterKelvin * initialTemperature /
        (4.0 * radiativeFlux);
    const double firstShellThicknessMeters = std::min(sphere.radiusMeters, radiationLengthMeters / samplesPerDoubling);
    const double growth = std::exp2(1.0 / samplesPerDoubling);
    auto shells = buildRadialShells(sphere, firstShellThicknessMeters, growth);
    const double diffusivity = sphere.thermalConductivityWattsPerMeterKelvin /
        (sphere.densityKilogramsPerCubicMeter * sphere.specificHeatCapacityJoulesPerKilogramKelvin);
    const double firstStepSeconds = firstShellThicknessMeters * firstShellThicknessMeters / diffusivity;
    double emittedEnergy = 0.0;
    double currentSeconds = 0.0;
    while (currentSeconds < elapsedSeconds) {
        const double stepSeconds = std::min(elapsedSeconds - currentSeconds,
            std::max(firstStepSeconds, currentSeconds * (growth - 1.0)));
        surfaceTemperature = advanceRadialCooling(shells, sphere, stepSeconds);
        radiativeFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(sphere.emissivity, surfaceTemperature, 0.0);
        emittedEnergy += stepSeconds * radiativeFlux;
        currentSeconds += stepSeconds;
    }
    double interiorLoss = 0.0;
    for (const auto& shell : shells) {
        interiorLoss += shell.temperatureDropKelvin * shell.heatCapacityJoulesPerSquareMeterKelvin;
    }
    return {
        {surfaceTemperature, initialEnergy - interiorLoss, emittedEnergy, radiativeFlux},
        {
            observationDepthMeters,
            initialTemperature - sampleInteriorDrop(shells, initialTemperature - surfaceTemperature, observationDepthMeters),
            initialTemperature - shells.back().temperatureDropKelvin,
            initialTemperature - interiorLoss / inventory.surfaceEnergyBudget.heatCapacityJoulesPerSquareMeterKelvin,
        },
        interiorLoss,
    };
}

} // namespace derivean::simulation::radialCooling
