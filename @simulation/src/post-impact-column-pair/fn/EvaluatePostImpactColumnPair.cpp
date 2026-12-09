#include "post-impact-column-pair/fn/EvaluatePostImpactColumnPair.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"
#include "post-impact-column-pair/fn/ExchangePostImpactLateralHeat.hpp"
#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"
#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-relief/fn/MeasurePostImpactVolumeChange.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::simulation::postImpact {

namespace {

using mixtureRadialCooling::MixtureCoolingShell;

[[nodiscard]] PostImpactColumnReadings measureColumn(std::span<const MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double radiatedEnergy) noexcept {
    double energyLoss = 0.0;
    for (const auto& shell : shells) energyLoss -= shell.enthalpyChangeJoulesPerSquareMeter;
    const double solidDepth = measurePostImpactSolidDepthMeters(shells, surfaceTemperatureKelvin);
    return {surfaceTemperatureKelvin, solidDepth, energyLoss, radiatedEnergy,
        measurePostImpactVolumeChangeCubicMetersPerSquareMeter(solidDepth)};
}

} // namespace

std::optional<PostImpactColumnPairReadings> evaluatePostImpactColumnPair(double elapsedSeconds,
    MantleConvection eastConvection, std::uint32_t samplesPerDoubling) {
    if (!std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0) return std::nullopt;
    auto setup = buildPostImpactCoolingSetup(samplesPerDoubling);
    if (!setup) return std::nullopt;
    auto west = std::move(setup->shells);
    initializeMantleAdiabat(west);
    auto east = west;
    const bool eastCirculates = eastConvection == MantleConvection::Enabled;
    auto westTrial = west;
    auto eastTrial = east;
    std::vector<mixtureRadialCooling::MixtureCoolingIteration> iteration(west.size());
    double westSurface = mantlePotentialTemperatureKelvin;
    double eastSurface = mantlePotentialTemperatureKelvin;
    double westRadiated = 0.0;
    double eastRadiated = 0.0;
    double westToEast = 0.0;
    double currentSeconds = 0.0;
    const auto advance = [&](auto& trial, double step) {
        return mixtureRadialCooling::advanceMixtureRadialCooling(setup->enthalpyTable, trial,
            iteration, setup->surfaceResistance, bareSurfaceEmissivity, step);
    };
    const auto radiativeFlux = [](double temperature) {
        return material::computeRadiativeHeatFluxWattsPerSquareMeter(bareSurfaceEmissivity, temperature, 0.0);
    };
    while (currentSeconds < elapsedSeconds) {
        double step = std::min(elapsedSeconds - currentSeconds, std::max(setup->firstStepSeconds, currentSeconds * setup->stepGrowth));
        bool accepted = false;
        while (currentSeconds + step > currentSeconds) {
            westTrial = west;
            eastTrial = east;
            const auto exchanged = exchangePostImpactLateralHeat(setup->enthalpyTable, westTrial, eastTrial, step);
            if (!exchanged) return std::nullopt;
            preparePostImpactConvection(westTrial, westSurface);
            if (eastCirculates) preparePostImpactConvection(eastTrial, eastSurface);
            const auto nextWest = advance(westTrial, step);
            const auto nextEast = nextWest ? advance(eastTrial, step) : std::nullopt;
            if (nextWest && nextEast) {
                west.swap(westTrial);
                east.swap(eastTrial);
                westSurface = *nextWest;
                eastSurface = *nextEast;
                westRadiated += step * radiativeFlux(westSurface);
                eastRadiated += step * radiativeFlux(eastSurface);
                westToEast += *exchanged;
                currentSeconds += step;
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if (!accepted) return std::nullopt;
    }
    const auto westReadings = measureColumn(west, westSurface, westRadiated);
    const auto eastReadings = measureColumn(east, eastSurface, eastRadiated);
    const double residual = (westRadiated - westReadings.storedEnergyLossJoulesPerSquareMeter) +
        (eastRadiated - eastReadings.storedEnergyLossJoulesPerSquareMeter);
    return PostImpactColumnPairReadings{westReadings, eastReadings, westToEast, residual};
}

} // namespace derivean::simulation::postImpact
