#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"

#include "mixture-radial-cooling/fn/IntegrateMixtureRadialCooling.hpp"
#include "mixture-radial-cooling/fn/SampleMixtureRadialTemperature.hpp"
#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"
#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"
#include "post-impact-relief/fn/MeasurePostImpactVolumeChange.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

std::optional<PostImpactCoolingState> evaluatePostImpactCooling(
    double elapsedSeconds, std::uint32_t samplesPerDoubling, double emissivity, MantleConvection convection
) {
    if (!(elapsedSeconds >= 0.0) || !std::isfinite(elapsedSeconds) || samplesPerDoubling == 0U ||
        !(emissivity >= 0.0 && emissivity <= 1.0)) {
        return std::nullopt;
    }
    auto setup = buildPostImpactCoolingSetup(samplesPerDoubling);
    if (!setup) return std::nullopt;
    auto& shells = setup->shells;
    const auto prepareStep = convection == MantleConvection::Enabled ? preparePostImpactConvection : nullptr;
    if (prepareStep != nullptr) {
        initializeMantleAdiabat(shells);
    }
    const auto boundary = mixtureRadialCooling::integrateMixtureRadialCooling(setup->enthalpyTable, shells, mantlePotentialTemperatureKelvin,
        setup->surfaceResistance, emissivity, setup->firstStepSeconds, setup->stepGrowth, elapsedSeconds, prepareStep);
    if (!boundary) {
        return std::nullopt;
    }
    double bodyHeatLoss = 0.0;
    double mantleMass = 0.0;
    double coreMass = 0.0;
    for (const auto& shell : shells) {
        bodyHeatLoss -= shell.enthalpyChangeJoulesPerSquareMeter;
        mantleMass += shell.constituentsPerSquareMeter[0].massKilograms;
        coreMass += shell.constituentsPerSquareMeter[1].massKilograms;
    }
    // The central cell stores enthalpy at its midpoint. Add its temperature change to the original center value.
    const auto& centralShell = shells.back();
    const double initialCenter = samplePostImpactState(surfaceRadiusMeters)->temperatureKelvin;
    const double initialCentralShell = samplePostImpactState(centralShell.midpointDepthMeters)->temperatureKelvin;
    const double centerTemperature = initialCenter + (centralShell.equilibrium.temperatureKelvin - initialCentralShell);
    double peakMantleConvectivePower = 0.0;
    if (prepareStep != nullptr) {
        prepareStep(shells, boundary->temperatureKelvin);
        peakMantleConvectivePower = measurePeakMantleConvectivePowerWatts(shells);
    }
    constexpr double area = 4.0 * std::numbers::pi * surfaceRadiusMeters * surfaceRadiusMeters;
    const double solidDepth = measurePostImpactSolidDepthMeters(shells, boundary->temperatureKelvin);
    return PostImpactCoolingState{
        boundary->temperatureKelvin,
        mixtureRadialCooling::sampleMixtureRadialTemperature(shells, boundary->temperatureKelvin, 1.0),
        mixtureRadialCooling::sampleMixtureRadialTemperature(shells, boundary->temperatureKelvin, 10.0),
        centerTemperature, solidDepth,
        bodyHeatLoss * area, boundary->emittedJoulesPerSquareMeter * area, boundary->radiativeFluxWattsPerSquareMeter * area,
        mantleMass * area, coreMass * area, peakMantleConvectivePower, measurePostImpactVolumeChangeCubicMetersPerSquareMeter(solidDepth),
    };
}

} // namespace derivean::simulation::postImpact
