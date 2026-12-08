#include "radial-cooling/fn/PrepareRadialConvection.hpp"

#include "gravity/fn/ComputeHomogeneousSphereGravity.hpp"
#include "phase-change/fn/PhaseThermodynamics.hpp"
#include "radial-cooling/fn/FindRadialThresholdDepth.hpp"
#include "thermal-convection/fn/ComputeConvectiveDiffusivity.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::radialCooling {

void prepareRadialConvection(
    std::span<RadialThermalShell> shells,
    const thermalSphere::ThermalSphereProperties& sphere,
    double surfaceTemperatureKelvin
) noexcept {
    if (!sphere.convection) {
        return;
    }
    const auto& properties = *sphere.convection;
    const double rigidBoundaryKelvin = std::lerp(sphere.phaseChange.liquidusKelvin, sphere.phaseChange.solidusKelvin,
        properties.maximumMobileSolidFraction);
    const double mobileDepthMeters = findRadialThresholdDepthMeters(shells,
        sphere.initialTemperatureKelvin - surfaceTemperatureKelvin, sphere.initialTemperatureKelvin - rigidBoundaryKelvin,
        sphere.radiusMeters);
    const double inverseConductiveDiffusivity = sphere.densityKilogramsPerCubicMeter *
        sphere.specificHeatCapacityJoulesPerKilogramKelvin / sphere.thermalConductivityWattsPerMeterKelvin;
    for (std::size_t shellIndex = 0; shellIndex + 1U < shells.size(); ++shellIndex) {
        auto& outer = shells[shellIndex];
        outer.inwardConvectiveConductanceWattsPerSquareMeterKelvin = 0.0;
        const double interfaceDepth = outer.inwardBoundaryDepthMeters;
        const auto& inner = shells[shellIndex + 1U];
        const double temperatureDifferenceKelvin = outer.temperatureDropKelvin - inner.temperatureDropKelvin;
        if (interfaceDepth <= mobileDepthMeters || temperatureDifferenceKelvin <= 0.0) {
            continue;
        }
        const double interfaceRadius = sphere.radiusMeters - interfaceDepth;
        const double midpointSpacing = inner.midpointDepthMeters - outer.midpointDepthMeters;
        const double interfaceDrop = std::lerp(outer.temperatureDropKelvin, inner.temperatureDropKelvin,
            (interfaceDepth - outer.midpointDepthMeters) / midpointSpacing);
        const double solidFraction = 1.0 - phaseChange::computeMeltFraction(sphere.initialTemperatureKelvin - interfaceDrop,
            sphere.phaseChange);
        const double diffusivity = thermalConvection::computeConvectiveDiffusivitySquareMetersPerSecond(
            temperatureDifferenceKelvin / midpointSpacing,
            std::min(interfaceDepth - mobileDepthMeters, interfaceRadius),
            gravity::computeHomogeneousSphereGravityMetersPerSecondSquared(interfaceRadius, sphere.densityKilogramsPerCubicMeter),
            sphere.densityKilogramsPerCubicMeter, solidFraction, properties
        );
        outer.inwardConvectiveConductanceWattsPerSquareMeterKelvin = outer.inwardConductanceWattsPerSquareMeterKelvin *
            diffusivity * inverseConductiveDiffusivity;
    }
}

} // namespace derivean::simulation::radialCooling
