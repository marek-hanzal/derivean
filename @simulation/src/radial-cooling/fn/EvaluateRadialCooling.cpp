#include "radial-cooling/fn/EvaluateRadialCooling.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "phase-change/fn/PhaseThermodynamics.hpp"
#include "radial-cooling/fn/BuildRadialShells.hpp"
#include "radial-cooling/fn/FindRadialThresholdDepth.hpp"
#include "radial-cooling/fn/MeasureConvectiveHeat.hpp"
#include "radial-cooling/fn/PrepareRadialConvection.hpp"
#include "thermal-sphere/fn/BuildSphericalThermalReservoir.hpp"
#include "radiating-surface/fn/ComputeRadiationResistanceLength.hpp"
#include "radiating-surface/fn/ComputeSphericalSurfaceResistance.hpp"
#include "thermal-column/fn/AdvanceThermalColumn.hpp"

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

std::optional<RadialCoolingState> evaluateRadialCooling(
    const thermalSphere::ThermalSphereProperties& sphere,
    double elapsedSeconds,
    double observationDepthMeters,
    std::uint32_t samplesPerDoubling
) {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0 || samplesPerDoubling == 0U) {
        return std::nullopt;
    }
    const auto inventory = thermalSphere::buildSphericalThermalReservoir(sphere);
    const double initialTemperature = sphere.initialTemperatureKelvin;
    const double initialMeltFraction = phaseChange::computeMeltFraction(initialTemperature, sphere.phaseChange);
    const double initialEnergy = inventory.surfaceEnergyBudget.initialEnergyJoulesPerSquareMeter +
        initialMeltFraction * sphere.phaseChange.fusionEnthalpyJoulesPerKilogram *
        inventory.massKilograms / inventory.radiatingAreaSquareMeters;
    double surfaceTemperature = initialTemperature;
    double radiativeFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(sphere.emissivity, initialTemperature, 0.0);
    if (elapsedSeconds == 0.0 || radiativeFlux == 0.0) {
        return RadialCoolingState{
            {initialTemperature, initialEnergy, 0.0, radiativeFlux},
            {observationDepthMeters, initialTemperature, initialTemperature, initialTemperature, initialMeltFraction,
                initialMeltFraction == 0.0 ? sphere.radiusMeters : 0.0},
            initialMeltFraction,
            initialEnergy,
            0.0,
            {},
        };
    }

    // Match the near-boundary resolution to the initial differential radiation resistance, k / (4 epsilon sigma T^3).
    const double radiationLengthMeters = radiatingSurface::computeRadiationResistanceLengthMeters(
        sphere.thermalConductivityWattsPerMeterKelvin, initialTemperature, radiativeFlux);
    const double firstShellThicknessMeters = std::min(sphere.radiusMeters, radiationLengthMeters / samplesPerDoubling);
    const double growth = std::exp2(1.0 / samplesPerDoubling);
    auto shells = buildRadialShells(sphere, firstShellThicknessMeters, growth);
    if (shells.empty()) {
        return std::nullopt;
    }
    const double surfaceResistance = radiatingSurface::computeSphericalSurfaceResistance(
        shells.front().midpointDepthMeters, sphere.radiusMeters, sphere.thermalConductivityWattsPerMeterKelvin);
    // Resolve the changing buoyancy and phase boundary in the lagged transport coefficient.
    // See the radial convection resolution check in docs/architecture.md.
    constexpr double convectiveTimeRefinementFactor = 4.0;
    const double temporalGrowth = sphere.convection ? std::exp2(1.0 / (convectiveTimeRefinementFactor * samplesPerDoubling)) : growth;
    const double diffusivity = sphere.thermalConductivityWattsPerMeterKelvin /
        (sphere.densityKilogramsPerCubicMeter * sphere.specificHeatCapacityJoulesPerKilogramKelvin);
    const double firstStepSeconds = firstShellThicknessMeters * firstShellThicknessMeters / diffusivity;
    double emittedEnergy = 0.0;
    double currentSeconds = 0.0;
    while (currentSeconds < elapsedSeconds) {
        const double stepSeconds = std::min(elapsedSeconds - currentSeconds,
            std::max(firstStepSeconds, currentSeconds * (temporalGrowth - 1.0)));
        prepareRadialConvection(shells, sphere, surfaceTemperature);
        const auto nextSurfaceTemperature = thermalColumn::advanceThermalColumn(shells, sphere, surfaceResistance, stepSeconds);
        if (!nextSurfaceTemperature) {
            return std::nullopt;
        }
        surfaceTemperature = *nextSurfaceTemperature;
        radiativeFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(sphere.emissivity, surfaceTemperature, 0.0);
        emittedEnergy += stepSeconds * radiativeFlux;
        currentSeconds += stepSeconds;
    }
    const double latentSlope = phaseChange::computeLatentEnthalpySlopeRatio(
        sphere.specificHeatCapacityJoulesPerKilogramKelvin, sphere.phaseChange
    );
    double sensibleLoss = 0.0;
    double latentLoss = 0.0;
    for (const auto& shell : shells) {
        sensibleLoss += shell.temperatureDropKelvin * shell.heatCapacityJoulesPerSquareMeterKelvin;
        latentLoss += phaseChange::computeLatentEnthalpyLossEquivalentKelvin(
            initialTemperature, shell.temperatureDropKelvin, latentSlope, sphere.phaseChange
        ) * shell.heatCapacityJoulesPerSquareMeterKelvin;
    }
    const double interiorLoss = sensibleLoss + latentLoss;
    const double surfaceDrop = initialTemperature - surfaceTemperature;
    const double sampledTemperature = initialTemperature - sampleInteriorDrop(shells, surfaceDrop, observationDepthMeters);
    return RadialCoolingState{
        {surfaceTemperature, initialEnergy - interiorLoss, emittedEnergy, radiativeFlux},
        {
            observationDepthMeters,
            sampledTemperature,
            initialTemperature - shells.back().temperatureDropKelvin,
            initialTemperature - sensibleLoss / inventory.surfaceEnergyBudget.heatCapacityJoulesPerSquareMeterKelvin,
            phaseChange::computeMeltFraction(sampledTemperature, sphere.phaseChange),
            findRadialThresholdDepthMeters(shells, surfaceDrop, initialTemperature - sphere.phaseChange.solidusKelvin,
                sphere.radiusMeters),
        },
        phaseChange::computeMeltFraction(surfaceTemperature, sphere.phaseChange),
        initialEnergy,
        interiorLoss,
        measureConvectiveHeat(shells, sphere.radiusMeters),
    };
}

} // namespace derivean::simulation::radialCooling
