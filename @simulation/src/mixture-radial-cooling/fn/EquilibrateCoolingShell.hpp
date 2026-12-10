#pragma once

#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/MixtureConstituentMasses.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <cmath>

namespace derivean::simulation::mixtureRadialCooling {

[[nodiscard]] inline std::optional<mixtureCooling::MixtureEquilibrium> equilibrateCoolingShell(
    const mixtureCooling::MixtureEnthalpyTable& referenceTable, const MixtureCoolingShell& geometry,
    double enthalpyJoulesPerSquareMeter, std::size_t hint) noexcept {
    const auto& liquid = geometry.liquidEquilibriumReference;
    const auto& table = geometry.localEnthalpyTable ? *geometry.localEnthalpyTable : referenceTable;
    if (liquid.heatCapacityJoulesPerSquareMeterKelvin > 0.0 &&
        enthalpyJoulesPerSquareMeter > liquid.enthalpyJoulesPerSquareMeter &&
        std::isfinite(enthalpyJoulesPerSquareMeter)) {
        const double temperature =
            liquid.temperatureKelvin + (enthalpyJoulesPerSquareMeter - liquid.enthalpyJoulesPerSquareMeter) /
                                           liquid.heatCapacityJoulesPerSquareMeterKelvin;
        if (!std::isfinite(temperature)) {
            return std::nullopt;
        }
        return mixtureCooling::MixtureEquilibrium{temperature, 1.0, 1.0 / liquid.heatCapacityJoulesPerSquareMeterKelvin,
                                                  table.knots.size()};
    }
    return mixtureCooling::equilibrateMixtureEnthalpy(
        table, mixtureCooling::mixtureConstituentMasses(geometry.constituentsPerSquareMeter),
        enthalpyJoulesPerSquareMeter, hint);
}

} // namespace derivean::simulation::mixtureRadialCooling
