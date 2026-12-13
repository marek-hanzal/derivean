#include "SimulationTestSupport.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <set>

namespace derivean::simulation::test {
namespace {

using world::QuantityCount;

// Add whole SI units and sub-unit tails separately. An entire planet exceeds
// 128 bits at local precision. Even 2^32 portions fit after this split.
struct Total {
    QuantityCount whole{};
    QuantityCount tails{};
};

void add(Total& total, QuantityCount counts, unsigned fractionBits) {
    const auto scale = static_cast<QuantityCount>(world::UnsignedCount{1} << fractionBits);
    total.whole += counts / scale;
    total.tails += counts % scale;
}

bool equals(const Total& total, QuantityCount expected, unsigned fractionBits) {
    const auto scale = static_cast<QuantityCount>(world::UnsignedCount{1} << fractionBits);
    return total.whole + total.tails / scale == expected && total.tails % scale == 0;
}

struct Region {
    Total mass{};
    Total energy{};
    double maximumDensityError{};
    double maximumSpecificEnergyError{};
    double minimumVolume{std::numeric_limits<double>::max()};
    double maximumVolume{};
};

// Independent decimal scenario budgets. Geometric references use the exact
// sphere and shell instead of summing the grid's own integration weights.
constexpr std::array expectedMass{QuantityCount{1'940'965} * 1'000'000'000'000'000'000,
                                  QuantityCount{4'031'235} * 1'000'000'000'000'000'000};
constexpr std::array expectedSpecificEnergy{4'500'000, 4'000'000};
constexpr auto metalVolume = 4. * std::numbers::pi / 3. * 3'480'000. * 3'480'000. * 3'480'000.;
constexpr auto sphereVolume = 4. * std::numbers::pi / 3. * 6'371'000. * 6'371'000. * 6'371'000.;
constexpr std::array expectedDensity{1.940965e24 / metalVolume, 4.031235e24 / (sphereVolume - metalVolume)};

void checkRegion(int& failures, const Region& region, std::size_t material, bool varied) {
    const bool metal = material == 0;
    requireSimulationCondition(failures, region.minimumVolume < region.maximumVolume,
                               "The control exercises unequal cell volumes");
    requireSimulationCondition(failures, equals(region.mass, expectedMass[material], world::massFractionBits),
                               metal ? "Exact metal mass of 1.940965e24 kg" : "Exact silicate mass of 4.031235e24 kg");
    requireSimulationCondition(failures,
                               equals(region.energy, expectedMass[material] * expectedSpecificEnergy[material],
                                      world::internalEnergyFractionBits),
                               metal ? "Exact metal energy of 8.7343425e30 J"
                                     : "Exact silicate energy of 1.612494e31 J");
    // Include the grid's projection and quadrature error against the analytic
    // spheres. Specific energy only rounds two projections and their quotient.
    requireSimulationNear(failures, metal ? "Metal density maximum error" : "Silicate density maximum error",
                          region.maximumDensityError, 0., expectedDensity[material] * 1.e-12, "kg/m³");
    const double projectionTolerance = 3. * std::numeric_limits<double>::epsilon() * expectedSpecificEnergy[material];
    if (varied) {
        requireSimulationCondition(failures,
                                   region.maximumSpecificEnergyError > projectionTolerance &&
                                       region.maximumSpecificEnergyError <= 131'072. + projectionTolerance,
                                   metal ? "Bounded, nonuniform metal energy (J/kg)"
                                         : "Bounded, nonuniform silicate energy (J/kg)");
        return;
    }
    requireSimulationNear(failures,
                          metal ? "Metal specific energy maximum error" : "Silicate specific energy maximum error",
                          region.maximumSpecificEnergyError, 0., projectionTolerance, "J/kg");
}

void checkOwners(int& failures, const world::MaterialInventory& inventory, bool varied) {
    const auto& grid = *inventory.grid;
    std::array<Region, 2> regions{};
    std::set<std::uint64_t> identifiers;
    std::size_t emptyCount = 0;
    const auto visit = [&](const world::VolumeAddress& address, std::size_t material) {
        const auto view = world::materialAt(inventory, address);
        if (material == regions.size()) {
            ++emptyCount;
            return view.state == world::MaterialState::Empty && view.portions.empty() &&
                   !world::specificInternalEnergyJoulesPerKilogram(view);
        }
        if (view.state != world::MaterialState::Single || view.portions.size() != 1) {
            return false;
        }
        const auto& portion = view.portions.front();
        const auto& balance = portion.balance;
        const auto& identity = world::definitionAt(view, 0).identity;
        const auto& fractions = inventory.compositions.at(portion.composition).massFractions;
        if (identity.name != (material == 0 ? "metal" : "silicate") || identity.version != 1 || fractions.size() != 1 ||
            fractions.front().first != identity.name || fractions.front().second != 1. || view.owner != address ||
            portion.origin != address || !portion.identifier || !identifiers.insert(portion.identifier).second ||
            balance.mass <= 0 || balance.momentum != std::array<QuantityCount, 3>{}) {
            return false;
        }
        auto& region = regions.at(material);
        add(region.mass, balance.mass, world::massFractionBits);
        add(region.energy, balance.internalEnergy, world::internalEnergyFractionBits);
        const auto volume = world::volumeCubicMeters(grid, address);
        const auto density = world::massKilograms(balance) / volume;
        const auto specificEnergy = world::specificInternalEnergyJoulesPerKilogram(view).value();
        region.maximumDensityError =
            std::max(region.maximumDensityError, std::abs(density - expectedDensity[material]));
        region.maximumSpecificEnergyError =
            std::max(region.maximumSpecificEnergyError, std::abs(specificEnergy - expectedSpecificEnergy[material]));
        region.minimumVolume = std::min(region.minimumVolume, volume);
        region.maximumVolume = std::max(region.maximumVolume, volume);
        return density > 0. && std::isfinite(density);
    };

    // Traverse by column, independently of the assembly order. Include the
    // Cartesian centre explicitly. No column ever enters that block.
    bool valid = true;
    for (std::uint32_t column = 0; column < grid.totalCellCount; ++column) {
        for (std::uint32_t radial = 0; radial < grid.transitionIntervals + 5; ++radial) {
            const auto material = radial < grid.transitionIntervals       ? 0u
                                  : radial < grid.transitionIntervals + 4 ? 1u
                                                                          : 2u;
            valid &= visit(world::columnAddress(grid, radial, column), material);
        }
    }
    const auto width = grid.panelWidth;
    for (std::uint32_t index = 0; index < width * width * width; ++index) {
        valid &= visit({world::centerBlock, {index % width, index / width % width, index / width / width}}, 0);
    }
    requireSimulationCondition(failures,
                               valid && emptyCount == grid.totalCellCount &&
                                   identifiers.size() ==
                                       grid.totalCellCount * (grid.transitionIntervals + 4) + width * width * width,
                               "Every root is explicitly empty or has one distinct, stationary owner and one recipe");
    for (std::size_t material = 0; material < regions.size(); ++material) {
        checkRegion(failures, regions[material], material, varied);
    }
}
} // namespace

int runInitialInventoryTests() {
    int failures = 0;
    constexpr std::array radii{3'480'000., 4'778'250., 5'972'812.5, 6'271'453.125, 6'371'000., 7'963'750.};
    const auto grid = world::buildWorldGrid(10, radii, 6'371'000.);
    const auto inventory = planet::makeInitialInventory(grid, std::nullopt).value();
    checkOwners(failures, inventory, false);
    const auto seeded = planet::makeInitialInventory(grid, 42).value();
    checkOwners(failures, seeded, true);
    const auto reference = planet::validatedInitialProfile(inventory).value();
    requireSimulationCondition(failures, planet::validatedInitialProfile(seeded).value().shells == reference.shells,
                               "An energy redistribution leaves each shell's hydrostatics intact");

    auto changed = inventory;
    changed.compositions.front().massFractions.front().first = "silicate";
    requireSimulationCondition(failures, !planet::validatedInitialProfile(changed), "Reject a changed recipe");
    changed = inventory;
    const auto outer = world::columnAddress(*grid, grid->transitionIntervals + 4, 0);
    world::writableBlock(changed, outer).ranges.front().state = world::MaterialState::Unavailable;
    requireSimulationCondition(failures, !planet::validatedInitialProfile(changed),
                               "A missing exterior root is not empty");
    changed = inventory;
    world::writableBlock(changed, {0, {0, 0, 0}}).portions.front().balance.momentum[1] = 1;
    requireSimulationCondition(failures, !planet::validatedInitialProfile(changed),
                               "Reject one spurious momentum count");
    requireSimulationCondition(failures, planet::validatedInitialProfile(inventory).has_value(),
                               "Private edits preserve the original profile");
    // The stored distribution is authoritative. A balanced edit smaller than
    // a binary64 unit survives validation, but cannot move between materials.
    auto shifted = inventory;
    const auto core = world::columnAddress(*grid, 0, 0);
    const auto mantle = world::columnAddress(*grid, grid->transitionIntervals, 0);
    auto& metalPortions = world::writableBlock(shifted, core).portions;
    ++metalPortions[0].balance.internalEnergy;
    --metalPortions[1].balance.internalEnergy;
    requireSimulationCondition(failures, planet::validatedInitialProfile(shifted).has_value(),
                               "Accept an exact within-material redistribution of one energy count");
    ++metalPortions[1].balance.internalEnergy;
    --world::writableBlock(shifted, mantle).portions[0].balance.internalEnergy;
    requireSimulationCondition(failures, !planet::validatedInitialProfile(shifted),
                               "Detect a one-count transfer between the two separate budgets");
    auto excess = inventory;
    auto& nearCenter = world::writableBlock(excess, core).portions;
    // 2^50 mass counts per kg and 2^32 energy counts per joule.
    const auto limit = (nearCenter[0].balance.mass / 262'144) * 131'072;
    nearCenter[0].balance.internalEnergy += limit + 1;
    nearCenter[1].balance.internalEnergy -= limit + 1;
    requireSimulationCondition(failures, !planet::validatedInitialProfile(excess),
                               "Reject one count outside the energy envelope even when the sum is exact");
    requireSimulationCondition(failures,
                               !planet::makeInitialInventory(world::buildWorldGrid(1, radii, 6'371'000.), std::nullopt),
                               "Reject a grid too coarse to represent the local energy instead of overflowing");
    return failures;
}

} // namespace derivean::simulation::test
