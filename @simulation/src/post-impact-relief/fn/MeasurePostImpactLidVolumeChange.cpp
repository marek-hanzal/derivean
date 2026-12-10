#include "post-impact-relief/fn/MeasurePostImpactLidVolumeChange.hpp"

#include "mixture-radial-cooling/fn/SampleMixtureRadialTemperature.hpp"
#include "post-impact-pressure-phase/fn/SamplePostImpactSolidus.hpp"
#include "post-impact-relief/fn/MeasurePostImpactVolumeChange.hpp"
#include "silicate-elasticity/constant/ForsteriteThermalExpansion.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::simulation::postImpact {

namespace {

[[nodiscard]] double weightedTemperatureChange(double depthMeters, double temperatureChangeKelvin) noexcept {
    const double radiusRatio = 1.0 - depthMeters / surfaceRadiusMeters;
    return radiusRatio * radiusRatio * temperatureChangeKelvin;
}

[[nodiscard]] double integrateSolidTemperatureChange(double outerDepthMeters, double outerTemperatureKelvin,
                                                     double innerDepthMeters, double innerTemperatureKelvin) noexcept {
    // Simpson's rule integrates linear temperature times the quadratic spherical area factor exactly.
    const double outer = weightedTemperatureChange(outerDepthMeters, outerTemperatureKelvin);
    const double middle = weightedTemperatureChange(std::midpoint(outerDepthMeters, innerDepthMeters),
                                                    std::midpoint(outerTemperatureKelvin, innerTemperatureKelvin));
    const double inner = weightedTemperatureChange(innerDepthMeters, innerTemperatureKelvin);
    return (innerDepthMeters - outerDepthMeters) * (outer + 4.0 * middle + inner) / 6.0;
}

} // namespace

PostImpactLidVolumeChange measurePostImpactLidVolumeChange(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, double surfaceTemperatureKelvin,
    double solidDepthMeters) noexcept {
    const double depth = std::clamp(solidDepthMeters, 0.0, surfaceRadiusMeters - coreRadiusMeters);
    const double phaseChange = measurePostImpactVolumeChangeCubicMetersPerSquareMeter(depth);
    if (depth == 0.0 || shells.empty()) {
        return {phaseChange, 0.0};
    }
    double outerDepth = 0.0;
    double outerTemperature = surfaceTemperatureKelvin - samplePostImpactSolidusKelvin(shells, 0.0);
    double integratedTemperatureChange = 0.0;
    for (const auto& shell : shells) {
        if (shell.midpointDepthMeters >= depth) {
            break;
        }
        const double innerTemperature =
            shell.equilibrium.temperatureKelvin - readPostImpactSilicatePhase(shell).solidusKelvin;
        integratedTemperatureChange +=
            integrateSolidTemperatureChange(outerDepth, outerTemperature, shell.midpointDepthMeters, innerTemperature);
        outerDepth = shell.midpointDepthMeters;
        outerTemperature = innerTemperature;
    }
    const double bottomTemperature =
        mixtureRadialCooling::sampleMixtureRadialTemperature(shells, surfaceTemperatureKelvin, depth) -
        samplePostImpactSolidusKelvin(shells, depth);
    integratedTemperatureChange +=
        integrateSolidTemperatureChange(outerDepth, outerTemperature, depth, bottomTemperature);

    constexpr double solidVolumeRatio = mantleDensityKilogramsPerCubicMeter / mantleSolidDensityKilogramsPerCubicMeter;
    const double solidCooling = solidVolumeRatio *
                                silicateElasticity::forsteriteVolumetricThermalExpansionPerKelvinAt1200Kelvin *
                                integratedTemperatureChange;
    return {phaseChange + solidCooling, solidCooling};
}

} // namespace derivean::simulation::postImpact
