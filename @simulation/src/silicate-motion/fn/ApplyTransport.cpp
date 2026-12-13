#include "silicate-motion/fn/ApplyTransport.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::motion {
namespace {

// gather has detached every active plane, including those from cold storage.
// coversAllOwners excludes stock outside those planes. History pins recipes too.
std::vector<std::size_t> recipeUsers(const world::MaterialInventory& inventory) {
    std::vector<std::size_t> users(inventory.compositions.size());
    for (const auto& block : inventory.blocks) {
        for (const auto& plane : block) {
            if (!plane) {
                continue;
            }
            for (const auto& portion : plane->portions) {
                ++users.at(portion.composition);
            }
        }
    }
    for (const auto& event : inventory.history) {
        ++users.at(event.composition);
        ++users.at(event.recipientComposition);
    }
    return users;
}

bool mix(const Transport& transport, const FlowCell& cell, world::MaterialInventory& inventory,
         const std::vector<std::size_t>& users, double mass) {
    auto& recipe = cell.portion->composition;
    const auto& original = transport.fractions.at(recipe);
    const auto& differences = transport.incomingDifferences.at(cell.mixture - 1);
    chemistry::ElementMasses fractions{};
    for (std::size_t index = 0; index < fractions.size(); ++index) {
        fractions[index] = original[index] + differences[index] / mass;
        if (!(fractions[index] >= 0. && fractions[index] <= 1.)) {
            return false;
        }
    }
    if (fractions == original) {
        return true;
    }
    if (users[recipe] == 1) {
        inventory.compositions[recipe] = magma::silicateRecipe(fractions);
    } else {
        if (std::ranges::any_of(inventory.history, [&](const auto& event) {
                return event.sourceIdentifier == cell.portion->identifier ||
                       event.recipientIdentifier == cell.portion->identifier;
            })) {
            if (inventory.nextIdentifier == std::numeric_limits<std::uint64_t>::max()) {
                return false;
            }
            cell.portion->identifier = inventory.nextIdentifier++;
        }
        recipe = inventory.compositions.size();
        inventory.compositions.push_back(magma::silicateRecipe(fractions));
    }
    return true;
}
} // namespace

bool applyTransport(Transport& transport, world::MaterialInventory& inventory, double& mechanicalChange) {
    const auto users = recipeUsers(inventory);
    for (auto& cell : transport.cells) {
        auto& balance = cell.portion->balance;
        const double before = kineticEnergy(cell.mass, world::momentumKilogramMetersPerSecond(balance));
        if (!postChange(balance, cell.change) || balance.mass <= 0) {
            return false;
        }
        const double mass = world::massKilograms(balance);
        const double after = kineticEnergy(mass, world::momentumKilogramMetersPerSecond(balance));
        const double work = cell.mechanicalWork + (before - after);
        const auto correction = fluxPacket(0., work);
        if (!correction || !postChange(balance, *correction)) {
            return false;
        }
        mechanicalChange += work;
        if (cell.mixture && !mix(transport, cell, inventory, users, mass)) {
            return false;
        }
    }
    return std::isfinite(mechanicalChange);
}
} // namespace derivean::simulation::motion
