#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"

#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-diagnostics/fn/ReadPlanetMaterialChange.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <vector>

namespace derivean::engine::planetDiagnostics {
namespace {

[[nodiscard]] std::vector<world::ComponentMass> makeComponentMassList(
    const simulation::planetColumns::PlanetColumnBalance& balance) {
    std::vector<world::ComponentMass> masses;
    masses.reserve(8U);
    const double totalIronMass = balance.coreMassKilograms + balance.surfaceIronMassKilograms;
    if (totalIronMass > 0.0) {
        masses.push_back({simulation::thermodynamics::ironComponent, totalIronMass});
    }
    if (balance.mantleMassKilograms > 0.0) {
        masses.push_back({simulation::thermodynamics::forsteriteComponent, balance.mantleMassKilograms});
    }
    const double totalBasaltAndSilicateVaporMass = balance.basaltMassKilograms +
                                                   balance.atmosphericSilicateVaporMassKilograms +
                                                   balance.boundCarbonateCationMassKilograms;
    if (totalBasaltAndSilicateVaporMass > 0.0) {
        masses.push_back({simulation::thermodynamics::basaltComponent, totalBasaltAndSilicateVaporMass});
    }
    const double totalFelsicAndDissolvedSilicaMass = balance.felsicMassKilograms +
                                                     balance.dissolvedSurfaceSilicaMassKilograms +
                                                     balance.crustalPoreSilicaAndIronSoluteMassKilograms;
    if (totalFelsicAndDissolvedSilicaMass > 0.0) {
        masses.push_back({simulation::thermodynamics::felsicComponent, totalFelsicAndDissolvedSilicaMass});
    }
    if (balance.totalConservedWaterMassKilograms > 0.0) {
        masses.push_back({simulation::thermodynamics::waterComponent, balance.totalConservedWaterMassKilograms});
    }
    const double totalCarbonAndRedoxOxygenMass =
        balance.totalConservedElementalCarbonMassKilograms + balance.totalConservedRedoxOxygenMassKilograms;
    if (totalCarbonAndRedoxOxygenMass > 0.0) {
        masses.push_back({simulation::thermodynamics::carbonDioxideComponent, totalCarbonAndRedoxOxygenMass});
    }
    if (balance.totalConservedNitrogenMassKilograms > 0.0) {
        masses.push_back({simulation::thermodynamics::nitrogenComponent, balance.totalConservedNitrogenMassKilograms});
    }
    if (balance.totalConservedEvaporiteSaltMassKilograms > 0.0) {
        masses.push_back(
            {simulation::thermodynamics::evaporiteComponent, balance.totalConservedEvaporiteSaltMassKilograms});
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
        .externalLinearMomentumKilogramMetersPerSecond =
            balance.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond,
        .externalAngularMomentumKilogramMetersSquaredPerSecond =
            balance.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
    };
}

PlanetMaterialChange readPlanetMaterialChangeFromBalances(const simulation::planetColumns::PlanetColumnBalance& start,
                                                          const simulation::planetColumns::PlanetColumnBalance& end) {
    std::vector<world::ComponentMass> deltas{
        {simulation::thermodynamics::ironComponent, (end.coreMassKilograms + end.surfaceIronMassKilograms) -
                                                        (start.coreMassKilograms + start.surfaceIronMassKilograms)},
        {simulation::thermodynamics::forsteriteComponent, end.mantleMassKilograms - start.mantleMassKilograms},
        {simulation::thermodynamics::basaltComponent,
         (end.basaltMassKilograms + end.atmosphericSilicateVaporMassKilograms + end.boundCarbonateCationMassKilograms) -
             (start.basaltMassKilograms + start.atmosphericSilicateVaporMassKilograms +
              start.boundCarbonateCationMassKilograms)},
        {simulation::thermodynamics::felsicComponent,
         (end.felsicMassKilograms + end.dissolvedSurfaceSilicaMassKilograms +
          end.crustalPoreSilicaAndIronSoluteMassKilograms) -
             (start.felsicMassKilograms + start.dissolvedSurfaceSilicaMassKilograms +
              start.crustalPoreSilicaAndIronSoluteMassKilograms)},
        {simulation::thermodynamics::waterComponent,
         end.totalConservedWaterMassKilograms - start.totalConservedWaterMassKilograms},
        {simulation::thermodynamics::carbonDioxideComponent,
         (end.totalConservedElementalCarbonMassKilograms + end.totalConservedRedoxOxygenMassKilograms) -
             (start.totalConservedElementalCarbonMassKilograms + start.totalConservedRedoxOxygenMassKilograms)},
        {simulation::thermodynamics::nitrogenComponent,
         end.totalConservedNitrogenMassKilograms - start.totalConservedNitrogenMassKilograms},
        {simulation::thermodynamics::evaporiteComponent,
         end.totalConservedEvaporiteSaltMassKilograms - start.totalConservedEvaporiteSaltMassKilograms},
    };
    return PlanetMaterialChange{
        .componentMasses = std::move(deltas),
        .internalEnergyJoules = end.totalInternalEnergyJoules - start.totalInternalEnergyJoules,
        .externalLinearMomentumKilogramMetersPerSecond =
            core::subtractVectors(end.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond,
                                  start.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond),
        .externalAngularMomentumKilogramMetersSquaredPerSecond =
            core::subtractVectors(end.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                                  start.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond),
    };
}

std::expected<PlanetMaterialChange, std::string_view> readPlanetMaterialChange(
    const simulation::planetColumns::PlanetColumns& before, const simulation::planetColumns::PlanetColumns& after) {
    const auto start = simulation::planetColumns::computePlanetColumnBalance(before);
    const auto end = simulation::planetColumns::computePlanetColumnBalance(after);
    return readPlanetMaterialChangeFromBalances(start, end);
}

} // namespace derivean::engine::planetDiagnostics
