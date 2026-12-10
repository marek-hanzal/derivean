#pragma once

#include "mixture-radial-cooling/fn/SampleMixtureRadialTemperature.hpp"
#include "post-impact-lid-strain/fn/ComputePostImpactLidFreeStrain.hpp"
#include "post-impact-pressure-phase/fn/SamplePostImpactSolidus.hpp"
#include "thermoelastic-strip/schema/ThermalStrainSample.hpp"

#include <algorithm>
#include <vector>

namespace derivean::simulation::postImpact {

[[nodiscard]] inline std::vector<thermoelasticStrip::ThermalStrainSample> buildPostImpactLidStrainProfile(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, double surfaceTemperatureKelvin,
    double solidDepthMeters) {
    if (solidDepthMeters <= 0.0 || shells.empty()) {
        return {};
    }
    const auto solidEnd = std::ranges::lower_bound(shells, solidDepthMeters, {},
                                                   &mixtureRadialCooling::MixtureCoolingShell::midpointDepthMeters);
    std::vector<thermoelasticStrip::ThermalStrainSample> samples;
    samples.reserve(static_cast<std::size_t>(solidEnd - shells.begin()) + 2U);
    samples.push_back(
        {0.0, computePostImpactLidFreeStrain(surfaceTemperatureKelvin, samplePostImpactSolidusKelvin(shells, 0.0))});
    for (auto shell = shells.begin(); shell != solidEnd; ++shell) {
        samples.push_back({shell->midpointDepthMeters,
                           computePostImpactLidFreeStrain(shell->equilibrium.temperatureKelvin,
                                                          readPostImpactSilicatePhase(*shell).solidusKelvin)});
    }
    const double bottomTemperature =
        mixtureRadialCooling::sampleMixtureRadialTemperature(shells, surfaceTemperatureKelvin, solidDepthMeters);
    samples.push_back(
        {solidDepthMeters,
         computePostImpactLidFreeStrain(bottomTemperature, samplePostImpactSolidusKelvin(shells, solidDepthMeters))});
    return samples;
}

} // namespace derivean::simulation::postImpact
