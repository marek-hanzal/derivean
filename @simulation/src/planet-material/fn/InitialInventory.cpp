#include "planet-material/fn/InitialInventory.hpp"

#include "hydrostatics/fn/ShellMasses.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-balance/constant/Resolution.hpp"
#include "world-flux/fn/Proportion.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Coordinates.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

namespace derivean::simulation::planet {
std::span<const world::MaterialDefinition> initialMaterialCatalog() {
    static const std::array definitions{world::MaterialDefinition{{"metal", 1}, "metallic mixture"},
                                        world::MaterialDefinition{{"silicate", 1}, "silicate mixture"}};
    return definitions;
}

namespace {

constexpr std::size_t metal = 0;
constexpr std::size_t silicate = 1;

const auto& recipes() {
    static const std::array compositions{
        world::MaterialComposition{{{initialMaterialCatalog()[metal].identity.name, 1.}}},
        world::MaterialComposition{{{initialMaterialCatalog()[silicate].identity.name, 1.}}}};
    return compositions;
}

constexpr auto originEvent = "initial assembly";

// Wang et al. (2018), section 4.1 and table 3. Use only the core mass fraction.
// The initial specific energies are scenario inputs relative to each solid at 0 K.
constexpr auto metalMassKilograms = planetMassKilograms * 325 / 1'000;
constexpr std::array componentMassKilograms{metalMassKilograms, planetMassKilograms - metalMassKilograms};
constexpr std::array specificEnergyJoulesPerKilogram{4'500'000, 4'000'000};
constexpr auto exterior = componentMassKilograms.size();

// Use the common fractional precision for apportionment. Then both local mass
// and energy counts are exact integer products, even at a rounding boundary.
static_assert(world::massFractionBits >= world::internalEnergyFractionBits);
constexpr world::QuantityCount massUnitsPerKilogram = world::UnsignedCount{1}
                                                      << static_cast<unsigned>(world::internalEnergyFractionBits);
constexpr world::QuantityCount massCountsPerUnit =
    world::UnsignedCount{1} << static_cast<unsigned>(world::massFractionBits - world::internalEnergyFractionBits);
static_assert(planetMassKilograms * massUnitsPerKilogram > 0);

bool referenceGeometry(const world::WorldGrid& grid) {
    return grid.planetRadiusMeters == planetReferenceRadiusMeters &&
           std::ranges::equal(grid.sphericalRadiiMeters, referenceRadiiMeters);
}

std::size_t materialInPlane(const world::WorldGrid& grid, std::uint32_t block, std::uint32_t plane) {
    if (block == world::centerBlock || plane < grid.transitionIntervals) {
        return metal;
    }
    return grid.sphericalRadiiMeters[plane - grid.transitionIntervals] < planetReferenceRadiusMeters ? silicate
                                                                                                     : exterior;
}

template <class Visit> bool visitRoots(const world::WorldGrid& grid, Visit visit) {
    // In storage order, including all Cartesian planes that a column scan would miss.
    for (std::uint32_t block = 0; block <= world::centerBlock; ++block) {
        for (std::uint32_t plane = 0; plane < world::intervalCount(grid, block, 2); ++plane) {
            const auto material = materialInPlane(grid, block, plane);
            for (std::uint32_t row = 0; row < grid.panelWidth; ++row) {
                for (std::uint32_t column = 0; column < grid.panelWidth; ++column) {
                    if (!visit(world::VolumeAddress{block, {column, row, plane}}, material)) {
                        return false;
                    }
                }
            }
        }
    }
    return true;
}

template <class Visit> bool visitProfile(const world::WorldGrid& grid, Visit visit) {
    if (!referenceGeometry(grid)) {
        return false;
    }
    // The six transition panels differ only by a rigid rotation. Their metric
    // bounds and quadrature in world::volumeCubicMeters depend on the three
    // root coordinates alone. Spherical sectors use their own stored cell areas.
    const std::size_t width = grid.panelWidth;
    std::vector<double> transitionVolumes(width * width * grid.transitionIntervals);
    const auto volumeAt = [&](const world::VolumeAddress& address) {
        const auto [column, row, plane] = address.root;
        if (address.block == world::centerBlock || plane >= grid.transitionIntervals) {
            return world::volumeCubicMeters(grid, address);
        }
        auto& volume = transitionVolumes[(plane * width + row) * width + column];
        if (address.block == 0) {
            volume = world::volumeCubicMeters(grid, address);
        }
        return volume;
    };

    // Every base volume here is large enough that 2^-32 m³ captures all binary64
    // bits. Sum these weights exactly so no rounded global volume is fed back.
    std::array<world::UnsignedCount, componentMassKilograms.size()> totals{};
    std::vector<world::UnsignedCount> cumulative;
    cumulative.reserve(grid.totalCellCount * (grid.transitionIntervals + 2) + width * width * width);
    const auto measure = [&](const world::VolumeAddress& address, std::size_t material) {
        if (material == exterior) {
            return true;
        }
        const double weight = volumeAt(address) * 0x1p32;
        if (!(weight > 0. && weight < 0x1p128 && std::trunc(weight) == weight) ||
            __builtin_add_overflow(totals[material], static_cast<world::UnsignedCount>(weight), &totals[material])) {
            return false;
        }
        cumulative.push_back(totals[material]);
        return true;
    };
    if (!visitRoots(grid, measure)) {
        return false;
    }

    // Differences of rounded cumulative shares telescope to the exact target.
    // No single cell receives the accumulated rounding error of its neighbours.
    const auto definitions = initialMaterialCatalog();
    auto weight = cumulative.begin();
    std::array<world::QuantityCount, componentMassKilograms.size()> previous{};
    return visitRoots(grid, [&](const world::VolumeAddress& address, std::size_t material) {
        if (material == exterior) {
            return visit(address, {});
        }
        const auto assigned = world::flux::proportion(componentMassKilograms[material] * massUnitsPerKilogram,
                                                      *weight++, totals[material]);
        const auto amount = assigned - previous[material];
        previous[material] = assigned;
        world::MaterialBalance balance{};
        if (amount <= 0 || __builtin_mul_overflow(amount, massCountsPerUnit, &balance.mass) ||
            __builtin_mul_overflow(amount, specificEnergyJoulesPerKilogram[material], &balance.internalEnergy)) {
            return false;
        }
        const world::MaterialContribution contribution{definitions[material].identity, {balance, material, 0, address}};
        return visit(address, std::span{&contribution, 1});
    });
}

} // namespace

std::optional<world::MaterialInventory> makeInitialInventory(std::shared_ptr<const world::WorldGrid> grid) {
    const auto definitions = initialMaterialCatalog();
    const auto& compositions = recipes();
    auto inventory = world::makeInventory(std::move(grid), {definitions.begin(), definitions.end()},
                                          {compositions.begin(), compositions.end()}, {originEvent});
    if (!inventory || !visitProfile(*inventory->grid, [&](const world::VolumeAddress& address,
                                                          std::span<const world::MaterialContribution> contributions) {
            return world::assignMaterial(*inventory, address, contributions);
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
        return portion.balance == initial.balance && portion.composition == initial.composition &&
               portion.origin == address && portion.originEvent == initial.originEvent &&
               portion.identifier == nextIdentifier++ && portion.entrySide == initial.entrySide &&
               portion.throughSide == initial.throughSide && portion.donorRadialIndex == 0 &&
               portion.entryRadialIndex == 0 && portion.transportedVolumeCubicMeters == 0.;
    };
    if (!visitProfile(*inventory.grid, matches) || nextIdentifier != inventory.nextIdentifier) {
        return {};
    }
    return integrateHydrostaticShells(*inventory.grid, masses);
}

} // namespace derivean::simulation::planet
