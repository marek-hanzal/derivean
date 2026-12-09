#include "post-impact-lid-stress/fn/MeasurePostImpactLidStress.hpp"

#include "mixture-radial-cooling/fn/SampleMixtureRadialTemperature.hpp"
#include "post-impact-lid-strain/fn/BuildPostImpactLidStrainProfile.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "thermoelastic-strip/fn/EvaluateThermoelasticStrip.hpp"

#include <numeric>

namespace derivean::simulation::postImpact {

thermoelasticStrip::ThermoelasticStripResponse measurePostImpactLidStress(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double solidDepthMeters) {
    const auto samples = buildPostImpactLidStrainProfile(shells, surfaceTemperatureKelvin, solidDepthMeters);
    return thermoelasticStrip::evaluateThermoelasticStrip(samples, silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin);
}

double measurePostImpactLidLayerStressPascals(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double solidDepthMeters, double outerDepthMeters, double innerDepthMeters) {
    if (outerDepthMeters < 0.0 || innerDepthMeters <= outerDepthMeters || innerDepthMeters > solidDepthMeters || shells.empty()) return 0.0;
    const auto strip = measurePostImpactLidStress(shells, surfaceTemperatureKelvin, solidDepthMeters);
    double integratedFreeStrain = 0.0;
    double previousDepth = outerDepthMeters;
    double previousStrain = computePostImpactLidFreeStrain(mixtureRadialCooling::sampleMixtureRadialTemperature(
        shells, surfaceTemperatureKelvin, outerDepthMeters));
    for (const auto& shell : shells) {
        if (shell.midpointDepthMeters >= innerDepthMeters) break;
        if (shell.midpointDepthMeters <= outerDepthMeters) continue;
        const double strain = computePostImpactLidFreeStrain(shell.equilibrium.temperatureKelvin);
        integratedFreeStrain += std::midpoint(previousStrain, strain) * (shell.midpointDepthMeters - previousDepth);
        previousDepth = shell.midpointDepthMeters;
        previousStrain = strain;
    }
    const double faceBoundaryTemperature = mixtureRadialCooling::sampleMixtureRadialTemperature(
        shells, surfaceTemperatureKelvin, innerDepthMeters);
    integratedFreeStrain += std::midpoint(previousStrain, computePostImpactLidFreeStrain(faceBoundaryTemperature)) *
        (innerDepthMeters - previousDepth);
    const double meanCompatibleStrain = strip.freeMeanStrain +
        strip.strainGradientPerMeter * (std::midpoint(outerDepthMeters, innerDepthMeters) - 0.5 * solidDepthMeters);
    return silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin *
        (meanCompatibleStrain - integratedFreeStrain / (innerDepthMeters - outerDepthMeters));
}

} // namespace derivean::simulation::postImpact
