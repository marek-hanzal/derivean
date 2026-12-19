#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"

#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-diagnostics/fn/ReadPlanetMaterialChange.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"

#include <vector>

namespace derivean::engine::planetDiagnostics {
namespace {

[[nodiscard]] std::vector<world::ComponentMass> makeComponentMassList(
    const simulation::planetColumns::PlanetColumnBalance& balance) {
    std::vector<world::ComponentMass> masses;
    masses.reserve(5U);
    if (balance.coreMassKilograms > 0.0) {
        masses.push_back({simulation::thermodynamics::ironComponent, balance.coreMassKilograms});
    }
    if (balance.mantleMassKilograms > 0.0) {
        masses.push_back({simulation::thermodynamics::forsteriteComponent, balance.mantleMassKilograms});
    }
    if (balance.basaltMassKilograms > 0.0) {
        masses.push_back({simulation::thermodynamics::basaltComponent, balance.basaltMassKilograms});
    }
    if (balance.felsicMassKilograms > 0.0) {
        masses.push_back({simulation::thermodynamics::felsicComponent, balance.felsicMassKilograms});
    }
    if (balance.waterMassKilograms > 0.0) {
        masses.push_back({simulation::thermodynamics::waterComponent, balance.waterMassKilograms});
    }
    return masses;
}

} // namespace

std::expected<PlanetMaterialTotals, std::string_view> readPlanetMaterialTotals(
    const simulation::planetColumns::PlanetColumns& columns) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("No committed planet columns");
    }
    const auto balance = simulation::planetColumns::computePlanetColumnBalance(columns);
    return PlanetMaterialTotals{
        .materialOwnerCount = static_cast<std::size_t>(columns.columnCount()) + 1U,
        .componentMasses = makeComponentMassList(balance),
        .massKilograms = balance.totalMassKilograms,
        .internalEnergyJoules = balance.totalInternalEnergyJoules,
        .momentumKilogramMetersPerSecond = {},
    };
}

std::expected<PlanetMaterialChange, std::string_view> readPlanetMaterialChange(
    const simulation::planetColumns::PlanetColumns& before, const simulation::planetColumns::PlanetColumns& after) {
    const auto start = simulation::planetColumns::computePlanetColumnBalance(before);
    const auto end = simulation::planetColumns::computePlanetColumnBalance(after);
    std::vector<world::ComponentMass> deltas{
        {simulation::thermodynamics::ironComponent, end.coreMassKilograms - start.coreMassKilograms},
        {simulation::thermodynamics::forsteriteComponent, end.mantleMassKilograms - start.mantleMassKilograms},
        {simulation::thermodynamics::basaltComponent, end.basaltMassKilograms - start.basaltMassKilograms},
        {simulation::thermodynamics::felsicComponent, end.felsicMassKilograms - start.felsicMassKilograms},
        {simulation::thermodynamics::waterComponent, end.waterMassKilograms - start.waterMassKilograms},
    };
    return PlanetMaterialChange{
        .componentMasses = std::move(deltas),
        .internalEnergyJoules = end.totalInternalEnergyJoules - start.totalInternalEnergyJoules,
        .momentumKilogramMetersPerSecond = {},
        .resolvedMotion = {},
    };
}

} // namespace derivean::engine::planetDiagnostics
