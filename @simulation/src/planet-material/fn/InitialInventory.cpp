#include "planet-material/fn/InitialInventory.hpp"

#include "hydrostatics/fn/ShellMasses.hpp"
#include "planet-material/fn/InitialPortions.hpp"
#include "world-material/fn/Inventory.hpp"

#include <array>
#include <utility>
#include <vector>

namespace derivean::simulation::planet {
std::span<const world::MaterialDefinition> initialMaterialCatalog() {
    static const std::array definitions{world::MaterialDefinition{{"metal", 1}, "metallic mixture"},
                                        world::MaterialDefinition{{"silicate", 1}, "silicate mixture"}};
    return definitions;
}

namespace {

const auto& recipes() {
    static const std::array compositions{
        world::MaterialComposition{{{initialMaterialCatalog()[assembly::metal].identity.name, 1.}}},
        world::MaterialComposition{{{initialMaterialCatalog()[assembly::silicate].identity.name, 1.}}}};
    return compositions;
}

constexpr auto originEvent = "initial assembly";

} // namespace

std::optional<world::MaterialInventory> makeInitialInventory(std::shared_ptr<const world::WorldGrid> grid,
                                                             std::optional<std::uint64_t> seed) {
    const auto definitions = initialMaterialCatalog();
    const auto& compositions = recipes();
    auto inventory = world::makeInventory(std::move(grid), {definitions.begin(), definitions.end()},
                                          {compositions.begin(), compositions.end()}, {originEvent});
    if (!inventory || !assembly::visitInitialPortions(*inventory->grid, seed,
                                                      [&](const world::VolumeAddress& address,
                                                          std::span<const world::MaterialContribution> contributions) {
                                                          return world::assignMaterial(*inventory, address,
                                                                                       contributions);
                                                      })) {
        return {};
    }
    return inventory;
}

std::optional<HydrostaticProfile> validatedInitialProfile(const world::MaterialInventory& inventory) {
    const auto definitions = initialMaterialCatalog();
    const auto& compositions = recipes();
    if (!inventory.grid || inventory.definitions.size() != definitions.size() ||
        inventory.compositions.size() != compositions.size() || inventory.events.size() != 1 ||
        inventory.events.front() != originEvent || !inventory.remainders.empty() || !inventory.layouts.empty() ||
        !inventory.movingParts.empty() || !inventory.partIndex.empty() || !inventory.partition.empty() ||
        !inventory.faceContinuation.remainders.empty() || !inventory.faceContinuation.nextOutlet.empty() ||
        !inventory.history.empty() || inventory.lastTransferInstant || !inventory.surfaceDisplacementsMeters.empty() ||
        !inventory.massResiduals.empty()) {
        return {};
    }
    for (std::size_t index = 0; index < definitions.size(); ++index) {
        const auto& definition = inventory.definitions[index];
        if (definition.identity != definitions[index].identity ||
            definition.structure != definitions[index].structure ||
            inventory.compositions[index].massFractions != compositions[index].massFractions) {
            return {};
        }
    }
    std::vector<HydrostaticMassCount> masses(inventory.grid->sphericalRadiiMeters.size());
    // Split joules and sub-joule tails so the planetary sum never has to
    // fit a local counter. Check each catalog entry separately, including
    // the last fractional bit of a saved portion.
    std::array<world::QuantityCount, assembly::componentMassKilograms.size()> whole{};
    std::array<world::QuantityCount, assembly::componentMassKilograms.size()> tails{};
    constexpr world::QuantityCount countsPerJoule = world::UnsignedCount{1}
                                                    << static_cast<unsigned>(world::internalEnergyFractionBits);
    world::MaterialView cursor{};
    std::uint64_t nextIdentifier = 1;
    const auto matches = [&](const world::VolumeAddress& address,
                             std::span<const world::MaterialContribution> expected) {
        world::readMaterialRange(inventory, address, cursor);
        // The validation cursor already pins the plane. Accumulate it on the
        // first root so even a one-plane cache never has to read it twice.
        if (address.root[0] == 0 && address.root[1] == 0 &&
            (!cursor.block ||
             !addHydrostaticPlane(*inventory.grid, address.block, address.root[2], *cursor.block, masses))) {
            return false;
        }
        if (expected.empty()) {
            return cursor.state == world::MaterialState::Empty && cursor.portions.empty();
        }
        if (cursor.state != world::MaterialState::Single || cursor.portions.size() != 1 ||
            world::definitionAt(cursor, 0).identity != expected.front().identity) {
            return false;
        }
        const auto& portion = cursor.portions.front();
        const auto& initial = expected.front().portion;
        const auto& balance = portion.balance;
        if (balance.mass != initial.balance.mass || balance.momentum != initial.balance.momentum ||
            balance.internalEnergy <= 0 || portion.composition != initial.composition) {
            return false;
        }
        const auto deviation = balance.internalEnergy - initial.balance.internalEnergy;
        const auto limit = (balance.mass / assembly::massCountsPerUnit) * maximumEnergyDeviationJoulesPerKilogram;
        if (deviation < -limit || deviation > limit) {
            return false;
        }
        whole[initial.composition] += deviation / countsPerJoule;
        tails[initial.composition] += deviation % countsPerJoule;
        return portion.origin == address && portion.originEvent == initial.originEvent &&
               portion.identifier == nextIdentifier++ && portion.entrySide == initial.entrySide &&
               portion.throughSide == initial.throughSide && portion.donorRadialIndex == 0 &&
               portion.entryRadialIndex == 0 && portion.transportedVolumeCubicMeters == 0.;
    };
    if (!assembly::visitInitialPortions(*inventory.grid, std::nullopt, matches) ||
        nextIdentifier != inventory.nextIdentifier) {
        return {};
    }
    for (std::size_t index = 0; index < whole.size(); ++index) {
        if (whole[index] + tails[index] / countsPerJoule != 0 || tails[index] % countsPerJoule != 0) {
            return {};
        }
    }
    return integrateHydrostaticShells(*inventory.grid, masses);
}

} // namespace derivean::simulation::planet
