#include "cooling-settling-sphere/fn/MeasureCoolingSettlingSphere.hpp"

#include "cooling-settling-sphere/fn/AdvanceSphereSettling.hpp"
#include "gravity/fn/ComputeShellGravitationalEnergy.hpp"
#include "material-enthalpy/fn/ComputeMaterialEnthalpy.hpp"
#include "solid-carrier-layer/fn/MeasureSolidCarrierLayerDepth.hpp"

#include <numbers>

namespace derivean::simulation::coolingSettlingSphere {

double sphereBindingEnergyJoules(double surfaceArea,
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, std::span<const CoupledSphereFace> faces) noexcept {
    double enclosedMass = 0.0;
    double bindingEnergy = 0.0;
    for (std::size_t count = shells.size(); count > 0U; --count) {
        const std::size_t shellIndex = count - 1U;
        const auto& shell = shells[shellIndex];
        const double massPerArea = shell.constituentsPerSquareMeter[0].massKilograms + shell.constituentsPerSquareMeter[1].massKilograms;
        bindingEnergy += gravity::computeShellGravitationalEnergyJoules(faces[shellIndex + 1U].radiusMeters,
            faces[shellIndex].radiusMeters, massPerArea / shell.volumePerSquareMeter, enclosedMass);
        enclosedMass += massPerArea * surfaceArea;
    }
    return bindingEnergy;
}

CoupledSphereState readCoolingSettlingSphere(const settlingEnthalpy::CoupledSettlingConfiguration& configuration,
    double surfaceArea, double surfaceTemperature, double heatPerArea, double emittedPerArea, double initialBindingEnergy,
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, std::span<const CoupledSphereFace> faces) {
    const auto& material = configuration.sphere.material;
    CoupledSphereState state{
        .surfaceTemperatureKelvin = surfaceTemperature,
        .solidCarrierLayerDepthMeters = solidCarrierLayer::measureSolidCarrierLayerDepthMeters(
            shells, configuration.carrierEnthalpy, surfaceTemperature, configuration.sphere.radiusMeters),
        .depositedHeatJoules = heatPerArea * surfaceArea,
        .bindingEnergyChangeJoules = sphereBindingEnergyJoules(surfaceArea, shells, faces) - initialBindingEnergy,
        .emittedJoules = emittedPerArea * surfaceArea,
    };
    double outerDepth = 0.0;
    state.shells.reserve(shells.size());
    for (std::size_t shellIndex = 0; shellIndex < shells.size(); ++shellIndex) {
        const auto& shell = shells[shellIndex];
        const auto& face = faces[shellIndex + 1U];
        const double temperature = shell.equilibrium.temperatureKelvin;
        const double isothermalMelt = shell.equilibrium.isothermalMeltFraction;
        const double faceArea = 4.0 * std::numbers::pi * face.radiusMeters * face.radiusMeters;
        const double flux = faceArea > 0.0 ? face.transfer.inwardRateCubicMetersPerSecond *
            material.dispersedDensityKilogramsPerCubicMeter / faceArea : 0.0;
        if (shellIndex + 1U < shells.size() && faceArea > 0.0) {
            const double convectiveFlux = shell.inwardConvectiveConductanceWattsPerSquareMeterKelvin *
                (shells[shellIndex + 1U].equilibrium.temperatureKelvin - temperature) * (surfaceArea / faceArea);
            if (convectiveFlux > state.convection.peakOutwardFluxWattsPerSquareMeter) {
                state.convection = {convectiveFlux, shell.inwardBoundaryDepthMeters};
            }
        }
        state.shells.push_back({outerDepth, shell.inwardBoundaryDepthMeters, temperature,
            materialEnthalpy::equilibriumMeltFraction(configuration.dispersedEnthalpy, temperature, isothermalMelt),
            materialEnthalpy::equilibriumMeltFraction(configuration.carrierEnthalpy, temperature, isothermalMelt),
            dispersedVolumeFraction(shell, material), flux});
        outerDepth = shell.inwardBoundaryDepthMeters;
        state.dispersedMassKilograms += shell.constituentsPerSquareMeter[0].massKilograms * surfaceArea;
        state.carrierMassKilograms += shell.constituentsPerSquareMeter[1].massKilograms * surfaceArea;
        state.enthalpyChangeJoules += shell.enthalpyChangeJoulesPerSquareMeter * surfaceArea;
    }
    return state;
}

} // namespace derivean::simulation::coolingSettlingSphere
