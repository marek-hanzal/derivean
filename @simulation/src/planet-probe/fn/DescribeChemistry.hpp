#pragma once

#include "chemistry/constant/StandardState.hpp"
#include "chemistry/schema/ElementMasses.hpp"
#include "planet-probe/fn/DescribeNamedAmounts.hpp"
#include "planet-probe/fn/PortionOxygen.hpp"
#include "planet/fn/ChemicalBalance.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describePortionOxygen(const world::MaterialIdentity& identity,
                                                          const world::MaterialComposition& composition) {
    const auto budget = portionOxygenPerKilogram(identity, composition);
    if (!budget) {
        return nullptr;
    }
    using chemistry::milligramsPerMoleOfOxygenAtoms;
    return {{"withFeO", budget->balanceWithFerrousIronMoles * milligramsPerMoleOfOxygenAtoms},
            {"withFe2O3", budget->balanceWithFerricIronMoles * milligramsPerMoleOfOxygenAtoms}};
}

[[nodiscard]] inline nlohmann::json describeChemistry(const PlanetMaterials& materials) {
    const auto balance = chemistryFromReadings(materials);
    if (!balance) {
        return nullptr;
    }
    auto elements = nlohmann::json::object();
    for (std::size_t index = 0; index < chemistry::elementCount; ++index) {
        elements[chemistry::elementNames[index]] = {{"target", balance->target[index]},
                                                    {"impactor", balance->impactor[index]},
                                                    {"metal", balance->metal[index]},
                                                    {"silicate", balance->silicate[index]},
                                                    {"gas", balance->gas[index]}};
    }
    auto equivalents = nlohmann::json::object();
    for (const auto& entry : chemistry::oxideBasis) {
        equivalents[entry.formula] = balance->equivalents.moles[entry.element];
    }
    const auto& oxygen = balance->oxygen;
    return {{"atomMoles", std::move(elements)},
            {"silicateOxideEquivalentMoles", std::move(equivalents)},
            {"silicateOxygenAtomMoles",
             {{"available", oxygen.availableMoles},
              {"dryOxidesWithoutIron", oxygen.dryOxidesWithoutIronMoles},
              {"dissolvedEquivalents", oxygen.dissolvedEquivalentsMoles},
              {"balanceWithFeO", oxygen.balanceWithFerrousIronMoles},
              {"balanceWithFe2O3", oxygen.balanceWithFerricIronMoles}}},
            {"gasMoles", describeNamedAmounts(atmosphere::gasNames, balance->gasMoles)},
            {"gasStandardReference",
             {{"scope", "molecular-and-atomic-species-only"},
              {"temperatureKelvin", chemistry::referenceTemperatureKelvin},
              {"pressurePascals", chemistry::referencePressurePascals},
              {"formationEnthalpyJoules", balance->standardGasFormationEnthalpyJoules}}}};
}

} // namespace derivean::simulation::planet
