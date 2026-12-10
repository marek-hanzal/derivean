#include "post-impact-convective-step/fn/AdvancePostImpactColumnCooling.hpp"

#include "post-impact-convective-step/fn/ExchangePostImpactConvectiveFace.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::postImpact {
namespace {

template <typename Shell>
bool exchangeColumnConvection(const mixtureCooling::MixtureEnthalpyTable& table,
                              std::span<const mixtureRadialCooling::MixtureCoolingShell> geometry,
                              std::span<Shell> trial, std::span<const double> referenceEnthalpies,
                              double stepSeconds) noexcept {
    const auto referenceEnthalpy = [&](std::size_t shell) {
        return referenceEnthalpies.empty() ? geometry[shell].initialEnthalpyJoulesPerSquareMeter
                                           : referenceEnthalpies[shell];
    };
    const auto exchangeFaces = [&](std::size_t start, double seconds) {
        for (std::size_t outer = start; outer + 1U < trial.size(); outer += 2U) {
            if (trial[outer].inwardConvectiveConductanceWattsPerSquareMeterKelvin == 0.0) {
                continue;
            }
            const auto inner = outer + 1U;
            const auto compact = [](const Shell& shell) {
                return mixtureRadialCooling::CompactMixtureCoolingShell{
                    shell.enthalpyChangeJoulesPerSquareMeter, shell.equilibrium,
                    shell.inwardConvectiveConductanceWattsPerSquareMeterKelvin};
            };
            auto outerState = compact(trial[outer]);
            auto innerState = compact(trial[inner]);
            if (!exchangePostImpactConvectiveFace(table, geometry[outer], geometry[inner], outerState, innerState,
                                                  {referenceEnthalpy(outer), referenceEnthalpy(inner)}, seconds)) {
                return false;
            }
            trial[outer].enthalpyChangeJoulesPerSquareMeter = outerState.enthalpyChangeJoulesPerSquareMeter;
            trial[inner].enthalpyChangeJoulesPerSquareMeter = innerState.enthalpyChangeJoulesPerSquareMeter;
            trial[outer].equilibrium = outerState.equilibrium;
            trial[inner].equilibrium = innerState.equilibrium;
        }
        return true;
    };
    // Keep the prepared conductances and sweep the disjoint radial faces in even–odd–even order.
    return exchangeFaces(0, 0.5 * stepSeconds) && exchangeFaces(1, stepSeconds) && exchangeFaces(0, 0.5 * stepSeconds);
}

} // namespace

bool maySplitPostImpactConvection(const PostImpactCoolingSetup& setup, double startAgeSeconds,
                                  double adaptiveStepSeconds) noexcept {
    // The usual logarithmic step has collapsed below the square-root precision scale.
    const double nominalStep = std::max(setup.firstStepSeconds, startAgeSeconds * setup.stepGrowth);
    return adaptiveStepSeconds <= nominalStep * std::sqrt(std::numeric_limits<double>::epsilon());
}

std::optional<double> advancePostImpactColumnCooling(
    const PostImpactCoolingSetup& setup, std::span<const mixtureRadialCooling::MixtureCoolingShell> geometry,
    std::span<mixtureRadialCooling::CompactMixtureCoolingShell> trial,
    std::span<mixtureRadialCooling::MixtureCoolingIteration> iteration, std::span<const double> referenceEnthalpies,
    double stepSeconds, double absorbedPowerWattsPerSquareMeter, bool allowSplit, bool& usedSplit) noexcept {
    const auto coupled = mixtureRadialCooling::advanceMixtureRadialCooling(
        setup.enthalpyTable, geometry, trial, iteration, referenceEnthalpies, setup.surfaceResistance,
        bareSurfaceEmissivity, stepSeconds, absorbedPowerWattsPerSquareMeter);
    if (coupled || !allowSplit) {
        return coupled;
    }
    if (!exchangeColumnConvection(setup.enthalpyTable, geometry, trial, referenceEnthalpies, stepSeconds)) {
        return std::nullopt;
    }
    const auto split = mixtureRadialCooling::advanceMixtureRadialConduction(
        setup.enthalpyTable, geometry, trial, iteration, referenceEnthalpies, setup.surfaceResistance,
        bareSurfaceEmissivity, stepSeconds, absorbedPowerWattsPerSquareMeter);
    usedSplit = split.has_value();
    return split;
}

std::optional<double> advancePostImpactColumnCooling(const PostImpactCoolingSetup& setup,
                                                     std::span<mixtureRadialCooling::MixtureCoolingShell> trial,
                                                     std::span<mixtureRadialCooling::MixtureCoolingIteration> iteration,
                                                     double emissivity, double stepSeconds, bool allowSplit,
                                                     bool& usedSplit) noexcept {
    const auto coupled = mixtureRadialCooling::advanceMixtureRadialCooling(
        setup.enthalpyTable, trial, iteration, setup.surfaceResistance, emissivity, stepSeconds);
    if (coupled || !allowSplit) {
        return coupled;
    }
    if (!exchangeColumnConvection(setup.enthalpyTable, trial, trial, {}, stepSeconds)) {
        return std::nullopt;
    }
    const auto split = mixtureRadialCooling::advanceMixtureRadialConduction(
        setup.enthalpyTable, trial, iteration, setup.surfaceResistance, emissivity, stepSeconds);
    usedSplit = split.has_value();
    return split;
}

} // namespace derivean::simulation::postImpact
