#include "mixture-radial-cooling/fn/EvaluateMixtureRadialCooling.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-radial-cooling/fn/BuildMixtureCoolingShells.hpp"
#include "mixture-radial-cooling/fn/IntegrateMixtureRadialCooling.hpp"
#include "mixture-radial-cooling/fn/SampleMixtureRadialTemperature.hpp"
#include "radiating-surface/fn/ComputeRadiationResistanceLength.hpp"
#include "radiating-surface/fn/ComputeSphericalSurfaceResistance.hpp"
#include "settling-enthalpy/fn/EquilibrateSettlingShell.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::mixtureRadialCooling {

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
    const auto boundary = integrateMixtureRadialCooling(*enthalpyTable, shells, initialSurfaceTemperature,
        surfaceResistance, emissivity, firstStep, growth - 1.0, elapsedSeconds);
    if (!boundary) {
        return std::nullopt;
    }
    const double surfaceTemperature = boundary->temperatureKelvin;

    double bodyHeatLoss = 0.0;
    double dispersedMassPerSquareMeter = 0.0;
    double carrierMassPerSquareMeter = 0.0;
    for (const auto& shell : shells) {
        bodyHeatLoss -= shell.enthalpyChangeJoulesPerSquareMeter;
        dispersedMassPerSquareMeter += shell.constituentsPerSquareMeter[0].massKilograms;
        carrierMassPerSquareMeter += shell.constituentsPerSquareMeter[1].massKilograms;
    }
    return MixtureRadialCoolingState{surfaceTemperature, sampleMixtureRadialTemperature(shells, surfaceTemperature, 1.0),
        sampleMixtureRadialTemperature(shells, surfaceTemperature, 10.0), shells.back().equilibrium.temperatureKelvin,
        bodyHeatLoss * area, boundary->emittedJoulesPerSquareMeter * area, boundary->radiativeFluxWattsPerSquareMeter * area,
        dispersedMassPerSquareMeter * area, carrierMassPerSquareMeter * area};
}

} // namespace derivean::simulation::mixtureRadialCooling
