#include "cooling-settling-sphere/fn/EvaluateCoolingSettlingSphere.hpp"

#include "cooling-settling-sphere/fn/AdvanceSphereSettling.hpp"
#include "cooling-settling-sphere/fn/MeasureCoolingSettlingSphere.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"
#include "mixture-radial-cooling/fn/BuildMixtureCoolingShells.hpp"
#include "mixture-radial-convection/fn/PrepareMixtureRadialConvection.hpp"
#include "settling-enthalpy/fn/EquilibrateSettlingShell.hpp"
#include "settling-enthalpy/fn/MeasureSettlingRegion.hpp"
#include "radiating-surface/fn/ComputeRadiationResistanceLength.hpp"
#include "radiating-surface/fn/ComputeSphericalSurfaceResistance.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::coolingSettlingSphere {

std::optional<CoupledSphereState> evaluateCoolingSettlingSphere(
    settlingEnthalpy::CoupledSettlingConfiguration configuration, double elapsedSeconds,
    double conductivity, double emissivity, std::uint32_t samplesPerDoubling, std::stop_token stop,
    std::optional<thermalConvection::ThermalConvectionProperties> convection
) {
    const auto& sphere = configuration.sphere;
    const auto& material = sphere.material;
    const double radius = sphere.radiusMeters;
    const double initialTemperature = configuration.initialOuterTemperatureKelvin;
    const auto positiveFinite = [](double value) { return value > 0.0 && std::isfinite(value); };
    if (stop.stop_requested() || !positiveFinite(radius) || !positiveFinite(initialTemperature) || !positiveFinite(conductivity) ||
        !positiveFinite(material.dispersedDensityKilogramsPerCubicMeter) || !positiveFinite(material.carrierDensityKilogramsPerCubicMeter) ||
        !positiveFinite(material.carrierDynamicViscosityPascalSeconds) || !positiveFinite(material.dropletDiameterMeters) ||
        !(elapsedSeconds >= 0.0) || !std::isfinite(elapsedSeconds) ||
        !(emissivity >= 0.0 && emissivity <= 1.0) || samplesPerDoubling == 0U) {
        return std::nullopt;
    }
    if (convection && (!positiveFinite(convection->volumetricThermalExpansionPerKelvin) ||
        !positiveFinite(convection->meltDynamicViscosityPascalSeconds) ||
        !(convection->maximumMobileSolidFraction > 0.0 && convection->maximumMobileSolidFraction <= 1.0))) {
        return std::nullopt;
    }
    configuration.referenceTemperatureKelvin = 0.0;
    const auto enthalpyTable = settlingEnthalpy::buildSettlingEnthalpyTable(configuration, configuration.referenceTemperatureKelvin);
    if (!enthalpyTable) {
        return std::nullopt;
    }
    const double area = 4.0 * std::numbers::pi * radius * radius;
    const double bodyVolume = area * radius / 3.0;
    const auto constituents = settlingEnthalpy::shellConstituents(configuration, sphere.dispersedVolumeFraction, bodyVolume);
    const double enthalpy = mixtureCooling::computeMixtureEnthalpyJoules(constituents, {initialTemperature, 1.0}, 0.0);
    const auto initial = settlingEnthalpy::equilibrateSettlingShell(
        configuration, *enthalpyTable, bodyVolume, sphere.dispersedVolumeFraction, enthalpy, 0.0);
    if (!initial) {
        return std::nullopt;
    }
    const std::array source{settlingEnthalpy::readSettlingShell(configuration, *initial, bodyVolume, 0.0, radius)};
    const double blackbodyFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(1.0, initialTemperature, 0.0);
    if (!positiveFinite(blackbodyFlux)) {
        return std::nullopt;
    }
    const double radiationLength = radiatingSurface::computeRadiationResistanceLengthMeters(conductivity, initialTemperature, blackbodyFlux);
    const double firstThickness = std::min(radius, radiationLength / samplesPerDoubling);
    const double growth = std::exp2(1.0 / samplesPerDoubling);
    auto shells = mixtureRadialCooling::buildMixtureCoolingShells(
        configuration, *enthalpyTable, source, conductivity, firstThickness, growth);
    if (shells.empty()) {
        return std::nullopt;
    }
    const double firstDepth = shells.front().midpointDepthMeters;
    const double surfaceResistance = radiatingSurface::computeSphericalSurfaceResistance(firstDepth, radius, conductivity);
    double sensibleCapacity = 0.0;
    for (const auto& constituent : shells.front().constituentsPerSquareMeter) {
        sensibleCapacity += constituent.massKilograms * constituent.enthalpy.liquidSpecificHeatJoulesPerKilogramKelvin;
    }
    const double firstStep = firstThickness * sensibleCapacity / conductivity;
    std::vector<CoupledSphereFace> faces(shells.size() + 1U);
    faces.front().radiusMeters = radius;
    for (std::size_t shellIndex = 0; shellIndex < shells.size(); ++shellIndex) {
        faces[shellIndex + 1U].radiusMeters = radius - shells[shellIndex].inwardBoundaryDepthMeters;
    }
    const double initialBindingEnergy = sphereBindingEnergyJoules(area, shells, faces);

    double surfaceTemperature = initialTemperature;
    double emitted = 0.0;
    double localHeat = 0.0;
    double elapsed = 0.0;
    std::vector<mixtureRadialCooling::MixtureCoolingIteration> iteration(shells.size());
    auto trial = shells;
    while (elapsed < elapsedSeconds && !stop.stop_requested()) {
        const double settlingStep = prepareSphereSettling(configuration, area, shells, faces);
        if (convection && !mixtureRadialConvection::prepareMixtureRadialConvection(
                shells, faces, configuration, *convection, surfaceTemperature)) {
            return std::nullopt;
        }
        double step = std::min({elapsedSeconds - elapsed, std::max(firstStep, elapsed * (growth - 1.0)), settlingStep});
        bool accepted = false;
        while (elapsed + step > elapsed && !stop.stop_requested()) {
            trial = shells;
            const auto heat = advanceSphereSettling(configuration, *enthalpyTable, area, step, trial, faces);
            const auto temperature = heat ? mixtureRadialCooling::advanceMixtureRadialCooling(
                *enthalpyTable, trial, iteration, surfaceResistance, emissivity, step) : std::nullopt;
            if (temperature) {
                trial.swap(shells);
                surfaceTemperature = *temperature;
                localHeat += *heat;
                emitted += step * material::computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, *temperature, 0.0);
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if (!accepted) {
            return std::nullopt;
        }
        elapsed += step;
    }
    if (stop.stop_requested()) {
        return std::nullopt;
    }
    static_cast<void>(prepareSphereSettling(configuration, area, shells, faces));
    return readCoolingSettlingSphere(configuration, area, surfaceTemperature, localHeat, emitted, initialBindingEnergy, shells, faces);
}

} // namespace derivean::simulation::coolingSettlingSphere
