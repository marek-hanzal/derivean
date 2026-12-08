#include "mixture-radial-cooling/fn/EvaluateMixtureRadialCooling.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"
#include "mixture-radial-cooling/fn/BuildMixtureCoolingShells.hpp"
#include "radiating-surface/fn/ComputeRadiationResistanceLength.hpp"
#include "radiating-surface/fn/ComputeSphericalSurfaceResistance.hpp"
#include "settling-enthalpy/fn/EquilibrateSettlingShell.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::mixtureRadialCooling {

namespace {

[[nodiscard]] double sampleTemperature(
    std::span<const MixtureCoolingShell> shells, double surfaceTemperature, double depthMeters
) noexcept {
    const auto inner = std::ranges::upper_bound(shells, depthMeters, {}, &MixtureCoolingShell::midpointDepthMeters);
    if (inner == shells.end()) {
        return shells.back().equilibrium.temperatureKelvin;
    }
    if (inner == shells.begin()) {
        return std::lerp(surfaceTemperature, inner->equilibrium.temperatureKelvin, depthMeters / inner->midpointDepthMeters);
    }
    const auto& outer = *(inner - 1);
    return std::lerp(outer.equilibrium.temperatureKelvin, inner->equilibrium.temperatureKelvin,
        (depthMeters - outer.midpointDepthMeters) / (inner->midpointDepthMeters - outer.midpointDepthMeters));
}

} // namespace

std::optional<MixtureRadialCoolingState> evaluateMixtureRadialCooling(
    const settlingEnthalpy::CoupledSettlingConfiguration& configuration, const settlingEnthalpy::SettlingRegion& source,
    double elapsedSeconds, double conductivityWattsPerMeterKelvin, double emissivity, std::uint32_t samplesPerDoubling
) {
    const double radius = configuration.sphere.radiusMeters;
    if (source.shells.empty() || source.shells.front().innerRadiusMeters != 0.0 || source.shells.back().outerRadiusMeters != radius ||
        !(radius > 0.0) || !std::isfinite(radius) || !(elapsedSeconds >= 0.0) || !std::isfinite(elapsedSeconds) ||
        !(conductivityWattsPerMeterKelvin > 0.0) || !std::isfinite(conductivityWattsPerMeterKelvin) ||
        !(emissivity >= 0.0 && emissivity <= 1.0) || samplesPerDoubling == 0U) {
        return std::nullopt;
    }
    const double area = 4.0 * std::numbers::pi * radius * radius;
    const double initialSurfaceTemperature = source.shells.back().temperatureKelvin;
    const double blackbodyFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(1.0, initialSurfaceTemperature, 0.0);
    if (!(blackbodyFlux > 0.0) || !std::isfinite(blackbodyFlux)) {
        return std::nullopt;
    }
    // Resolve the differential radiative resistance even for a non-radiating control.
    const double radiationLength = radiatingSurface::computeRadiationResistanceLengthMeters(
        conductivityWattsPerMeterKelvin, initialSurfaceTemperature, blackbodyFlux);
    const double firstThickness = std::min(radius, radiationLength / samplesPerDoubling);
    const double growth = std::exp2(1.0 / samplesPerDoubling);
    const auto enthalpyTable = settlingEnthalpy::buildSettlingEnthalpyTable(configuration, 0.0);
    if (!enthalpyTable) {
        return std::nullopt;
    }
    auto shells = buildMixtureCoolingShells(
        configuration, *enthalpyTable, source.shells, conductivityWattsPerMeterKelvin, firstThickness, growth);
    if (shells.empty()) {
        return std::nullopt;
    }
    const auto& outer = shells.front();
    const double surfaceResistance = radiatingSurface::computeSphericalSurfaceResistance(
        outer.midpointDepthMeters, radius, conductivityWattsPerMeterKelvin);
    double firstShellLiquidHeatCapacity = 0.0;
    for (const auto& constituent : outer.constituentsPerSquareMeter) {
        firstShellLiquidHeatCapacity += constituent.massKilograms * constituent.enthalpy.liquidSpecificHeatJoulesPerKilogramKelvin;
    }
    const double firstStep = firstThickness * firstShellLiquidHeatCapacity / conductivityWattsPerMeterKelvin;
    double surfaceTemperature = initialSurfaceTemperature;
    double radiativeFlux = emissivity * blackbodyFlux;
    double emitted = 0.0;
    double currentSeconds = 0.0;
    std::vector<MixtureCoolingIteration> iteration(shells.size());
    while (currentSeconds < elapsedSeconds) {
        double step = std::min(elapsedSeconds - currentSeconds, std::max(firstStep, currentSeconds * (growth - 1.0)));
        std::optional<double> nextSurface;
        while (currentSeconds + step > currentSeconds) {
            nextSurface = advanceMixtureRadialCooling(*enthalpyTable, shells, iteration, surfaceResistance, emissivity, step);
            if (nextSurface) {
                break;
            }
            // Shorten the step if the linear phase branches cannot resolve the nonlinear balance.
            step *= 0.5;
        }
        if (!nextSurface) {
            return std::nullopt;
        }
        surfaceTemperature = *nextSurface;
        radiativeFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, surfaceTemperature, 0.0);
        emitted += step * radiativeFlux;
        currentSeconds += step;
    }

    double bodyHeatLoss = 0.0;
    double dispersedMassPerSquareMeter = 0.0;
    double carrierMassPerSquareMeter = 0.0;
    for (const auto& shell : shells) {
        bodyHeatLoss -= shell.enthalpyChangeJoulesPerSquareMeter;
        dispersedMassPerSquareMeter += shell.constituentsPerSquareMeter[0].massKilograms;
        carrierMassPerSquareMeter += shell.constituentsPerSquareMeter[1].massKilograms;
    }
    return MixtureRadialCoolingState{surfaceTemperature, sampleTemperature(shells, surfaceTemperature, 1.0),
        sampleTemperature(shells, surfaceTemperature, 10.0), shells.back().equilibrium.temperatureKelvin,
        bodyHeatLoss * area, emitted * area, radiativeFlux * area, dispersedMassPerSquareMeter * area, carrierMassPerSquareMeter * area};
}

} // namespace derivean::simulation::mixtureRadialCooling
