#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-cooling/fn/BuildMixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/fn/IntegrateMixtureRadialCooling.hpp"
#include "mixture-radial-cooling/fn/SampleMixtureRadialTemperature.hpp"
#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingShells.hpp"
#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"
#include "radiating-surface/fn/ComputeRadiationResistanceLength.hpp"
#include "radiating-surface/fn/ComputeSphericalSurfaceResistance.hpp"
#include "thermal-profile/fn/FindSurfaceConnectedThreshold.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

std::optional<PostImpactCoolingState> evaluatePostImpactCooling(
    double elapsedSeconds, std::uint32_t samplesPerDoubling, double emissivity, MantleConvection convection
) {
    if (!(elapsedSeconds >= 0.0) || !std::isfinite(elapsedSeconds) || samplesPerDoubling == 0U ||
        !(emissivity >= 0.0 && emissivity <= 1.0)) {
        return std::nullopt;
    }
    constexpr double conductivity = mantleConductivityWattsPerMeterKelvin;
    constexpr double initialSurfaceTemperature = mantlePotentialTemperatureKelvin;
    const double blackbodyFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(1.0, initialSurfaceTemperature, 0.0);
    // Keep the same mesh in the insulated control. Only the boundary flux differs.
    const double firstThickness = radiatingSurface::computeRadiationResistanceLengthMeters(
        conductivity, initialSurfaceTemperature, blackbodyFlux) / samplesPerDoubling;
    const double stepGrowth = std::expm1(std::numbers::ln2 / samplesPerDoubling);
    const auto enthalpyTable = mixtureCooling::buildMixtureEnthalpyTable(coolingMaterials, 0.0);
    if (!enthalpyTable) {
        return std::nullopt;
    }
    auto shells = buildPostImpactCoolingShells(*enthalpyTable, firstThickness, 1.0 + stepGrowth);
    if (shells.empty()) {
        return std::nullopt;
    }
    const double surfaceResistance = radiatingSurface::computeSphericalSurfaceResistance(
        shells.front().midpointDepthMeters, surfaceRadiusMeters, conductivity);
    const double firstStep = firstThickness * shells.front().constituentsPerSquareMeter[0].massKilograms *
        mantleSpecificHeatJoulesPerKilogramKelvin / conductivity;
    const auto prepareStep = convection == MantleConvection::Enabled ? preparePostImpactConvection : nullptr;
    if (prepareStep != nullptr) {
        initializeMantleAdiabat(shells);
    }
    const auto boundary = mixtureRadialCooling::integrateMixtureRadialCooling(*enthalpyTable, shells,
        initialSurfaceTemperature, surfaceResistance, emissivity, firstStep, stepGrowth, elapsedSeconds, prepareStep);
    if (!boundary) {
        return std::nullopt;
    }
    using mixtureRadialCooling::MixtureCoolingShell;
    const double solidDepth = thermalProfile::findSurfaceConnectedThresholdDepthMeters(
        std::span<const MixtureCoolingShell>{shells}, -boundary->temperatureKelvin,
        -phaseChange::dryPeridotitePhaseChange.solidusKelvin, surfaceRadiusMeters,
        &MixtureCoolingShell::midpointDepthMeters,
        [](const MixtureCoolingShell& shell) { return -shell.equilibrium.temperatureKelvin; });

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
    return PostImpactCoolingState{
        boundary->temperatureKelvin,
        mixtureRadialCooling::sampleMixtureRadialTemperature(shells, boundary->temperatureKelvin, 1.0),
        mixtureRadialCooling::sampleMixtureRadialTemperature(shells, boundary->temperatureKelvin, 10.0),
        centerTemperature, solidDepth,
        bodyHeatLoss * area, boundary->emittedJoulesPerSquareMeter * area, boundary->radiativeFluxWattsPerSquareMeter * area,
        mantleMass * area, coreMass * area, peakMantleConvectivePower,
    };
}

} // namespace derivean::simulation::postImpact
