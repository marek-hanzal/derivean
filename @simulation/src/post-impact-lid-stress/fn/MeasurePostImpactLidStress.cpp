#include "post-impact-lid-stress/fn/MeasurePostImpactLidStress.hpp"

#include "mixture-radial-cooling/fn/SampleMixtureRadialTemperature.hpp"
#include "phase-change/constant/DryPeridotitePhaseChange.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "silicate-elasticity/constant/ForsteriteThermalExpansion.hpp"
#include "thermoelastic-strip/fn/EvaluateThermoelasticStrip.hpp"

#include <vector>

namespace derivean::simulation::postImpact {

thermoelasticStrip::ThermoelasticStripResponse measurePostImpactLidStress(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double solidDepthMeters) {
    if (solidDepthMeters <= 0.0 || shells.empty()) return {};
    const auto strainAtTemperature = [](double temperatureKelvin) {
        // Material joins the elastic section stress-free at the solidus.
        return silicateElasticity::forsteriteLinearThermalExpansionPerKelvinAt1200Kelvin *
            (temperatureKelvin - phaseChange::dryPeridotitePhaseChange.solidusKelvin);
    };
    std::vector<thermoelasticStrip::ThermalStrainSample> samples;
    samples.reserve(shells.size() + 2);
    samples.push_back({0.0, strainAtTemperature(surfaceTemperatureKelvin)});
    for (const auto& shell : shells) {
        if (shell.midpointDepthMeters >= solidDepthMeters) break;
        samples.push_back({shell.midpointDepthMeters, strainAtTemperature(shell.equilibrium.temperatureKelvin)});
    }
    const double solidBoundaryTemperature = mixtureRadialCooling::sampleMixtureRadialTemperature(
        shells, surfaceTemperatureKelvin, solidDepthMeters);
    samples.push_back({solidDepthMeters, strainAtTemperature(solidBoundaryTemperature)});
    return thermoelasticStrip::evaluateThermoelasticStrip(samples, silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin);
}

} // namespace derivean::simulation::postImpact
