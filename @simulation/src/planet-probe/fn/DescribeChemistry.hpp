#pragma once

#include "chemistry/constant/StandardState.hpp"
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
    return {
        {"withFeO", budget->balanceWithFerrousIronMoles * milligramsPerMoleOfOxygenAtoms},
        {"withFerrousIronAndSulfide", budget->balanceWithFerrousIronAndSulfideMoles * milligramsPerMoleOfOxygenAtoms},
        {"withFerrousIronAndSulfate", budget->balanceWithFerrousIronAndSulfateMoles * milligramsPerMoleOfOxygenAtoms},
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
    auto gases = nlohmann::json::object();
    for (std::size_t species = 0; species < atmosphere::gasCount; ++species) {
        gases[atmosphere::gasNames[species]] = balance->gasMoles[species];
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
              {"balanceWithFerrousIronAndSulfide", oxygen.balanceWithFerrousIronAndSulfideMoles},
              {"balanceWithFerrousIronAndSulfate", oxygen.balanceWithFerrousIronAndSulfateMoles},
              {"balanceWithFe2O3", oxygen.balanceWithFerricIronMoles}}},
            {"gasMoles", std::move(gases)},
            {"gasStandardReference",
             {{"temperatureKelvin", chemistry::referenceTemperatureKelvin},
              {"pressurePascals", chemistry::referencePressurePascals},
              {"formationEnthalpyJoules", balance->standardGasFormationEnthalpyJoules}}}};
}

} // namespace derivean::simulation::planet
