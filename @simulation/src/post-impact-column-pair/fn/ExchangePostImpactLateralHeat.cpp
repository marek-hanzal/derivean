#include "post-impact-column-pair/fn/ExchangePostImpactLateralHeat.hpp"

#include "conductive-heat-exchange/fn/ExchangeConductiveHeat.hpp"
#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/MixtureConstituentMasses.hpp"
#include "post-impact-column-pair/constant/PostImpactColumnWidth.hpp"

namespace derivean::simulation::postImpact {

namespace {

constexpr auto mantleReference = [] {
    auto reference = thermalSphere::referenceThermalSphere;
    reference.initialTemperatureKelvin = mantlePotentialTemperatureKelvin;
    reference.specificHeatCapacityJoulesPerKilogramKelvin = mantleSpecificHeatJoulesPerKilogramKelvin;
    return reference;
}();

[[nodiscard]] bool applyExchange(const mixtureCooling::MixtureEnthalpyTable& table,
    mixtureRadialCooling::MixtureCoolingShell& shell, double heatJoulesPerSquareMeter) noexcept {
    if (heatJoulesPerSquareMeter == 0.0) return true;
    const double change = shell.enthalpyChangeJoulesPerSquareMeter + heatJoulesPerSquareMeter;
    const auto equilibrium = mixtureCooling::equilibrateMixtureEnthalpy(table,
        mixtureCooling::mixtureConstituentMasses(shell.constituentsPerSquareMeter),
        shell.initialEnthalpyJoulesPerSquareMeter + change, shell.equilibrium.upperEnthalpyKnotIndex);
    if (!equilibrium) return false;
    shell.enthalpyChangeJoulesPerSquareMeter = change;
    shell.equilibrium = *equilibrium;
    return true;
}

} // namespace

std::optional<double> exchangePostImpactLateralHeat(
    const mixtureCooling::MixtureEnthalpyTable& table, std::span<mixtureRadialCooling::MixtureCoolingShell> west,
    std::span<mixtureRadialCooling::MixtureCoolingShell> east, double stepSeconds) noexcept {
    constexpr double mantleDepthMeters = surfaceRadiusMeters - coreRadiusMeters;
    const double widthSquared = postImpactColumnWidthMeters * postImpactColumnWidthMeters;
    double transferredHeat = 0.0;
    double previousDepth = 0.0;
    for (std::size_t shellIndex = 0; shellIndex < west.size(); ++shellIndex) {
        auto& westShell = west[shellIndex];
        auto& eastShell = east[shellIndex];
        if (westShell.inwardBoundaryDepthMeters > mantleDepthMeters) break;
        // Face width and centroid spacing shrink by the same radius ratio. Divide by the surface footprint.
        const double thickness = westShell.inwardBoundaryDepthMeters - previousDepth;
        previousDepth = westShell.inwardBoundaryDepthMeters;
        const double capacity = westShell.constituentsPerSquareMeter[0].massKilograms * mantleSpecificHeatJoulesPerKilogramKelvin;
        const auto exchange = conductiveHeatExchange::exchangeConductiveHeat(mantleReference,
            mantlePotentialTemperatureKelvin - westShell.equilibrium.temperatureKelvin,
            mantlePotentialTemperatureKelvin - eastShell.equilibrium.temperatureKelvin,
            capacity, mantleConductivityWattsPerMeterKelvin * thickness / widthSquared, stepSeconds);
        if (!exchange) return std::nullopt;
        const double heat = exchange->firstToSecondJoulesPerSquareMeter;
        if (!applyExchange(table, westShell, -heat) || !applyExchange(table, eastShell, heat)) return std::nullopt;
        transferredHeat += heat;
    }
    return transferredHeat;
}

} // namespace derivean::simulation::postImpact
