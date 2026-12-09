#include "post-impact-lid-stress/fn/MeasurePostImpactLidStress.hpp"

#include "mixture-radial-cooling/fn/SampleMixtureRadialTemperature.hpp"
#include "phase-change/constant/DryPeridotitePhaseChange.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "silicate-elasticity/constant/ForsteriteThermalExpansion.hpp"
#include "thermoelastic-strip/fn/EvaluateThermoelasticStrip.hpp"

#include <numeric>
#include <vector>

namespace derivean::simulation::postImpact {

namespace {

[[nodiscard]] constexpr double strainAtTemperature(double temperatureKelvin) noexcept {
    // Material joins the elastic section stress-free at the solidus.
    return silicateElasticity::forsteriteLinearThermalExpansionPerKelvinAt1200Kelvin *
        (temperatureKelvin - phaseChange::dryPeridotitePhaseChange.solidusKelvin);
}

} // namespace

thermoelasticStrip::ThermoelasticStripResponse measurePostImpactLidStress(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double solidDepthMeters) {
    if (solidDepthMeters <= 0.0 || shells.empty()) return {};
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

double measurePostImpactSurfaceLayerStressPascals(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double solidDepthMeters, double faceHeightMeters) {
    if (faceHeightMeters <= 0.0 || faceHeightMeters > solidDepthMeters || shells.empty()) return 0.0;
    const auto strip = measurePostImpactLidStress(shells, surfaceTemperatureKelvin, solidDepthMeters);
    double integratedFreeStrain = 0.0;
    double previousDepth = 0.0;
    double previousStrain = strainAtTemperature(surfaceTemperatureKelvin);
    for (const auto& shell : shells) {
        if (shell.midpointDepthMeters >= faceHeightMeters) break;
        const double strain = strainAtTemperature(shell.equilibrium.temperatureKelvin);
        integratedFreeStrain += std::midpoint(previousStrain, strain) * (shell.midpointDepthMeters - previousDepth);
        previousDepth = shell.midpointDepthMeters;
        previousStrain = strain;
    }
    const double faceBoundaryTemperature = mixtureRadialCooling::sampleMixtureRadialTemperature(
        shells, surfaceTemperatureKelvin, faceHeightMeters);
    integratedFreeStrain += std::midpoint(previousStrain, strainAtTemperature(faceBoundaryTemperature)) *
        (faceHeightMeters - previousDepth);
    const double meanCompatibleStrain = strip.freeMeanStrain +
        strip.strainGradientPerMeter * (0.5 * (faceHeightMeters - solidDepthMeters));
    return silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin *
        (meanCompatibleStrain - integratedFreeStrain / faceHeightMeters);
}

} // namespace derivean::simulation::postImpact
