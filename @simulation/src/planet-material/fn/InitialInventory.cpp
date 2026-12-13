#include "planet-material/fn/InitialInventory.hpp"

#include "free-surface/fn/FreeSurface.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "hydrostatics/fn/ShellMasses.hpp"
#include "planet-material/fn/InitialPortions.hpp"
#include "thermal-history/fn/ThermalAccounting.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"
#include "thermal-history/schema/ThermalHistory.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-material/fn/Inventory.hpp"

#include <array>
#include <cmath>
#include <numeric>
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
// The final spherical interval covers empty space above the surface.
constexpr auto silicateIntervals = referenceRadiiMeters.size() - 2;

bool validHistory(const world::WorldGrid& grid, time::SimulationClock clock, const ThermalHistory& history) {
    const auto cumulative = [](ThermalAmount before, ThermalAmount after) {
        return validCumulativeHeat(before) && validCumulativeHeat(after) && before <= after;
    };
    const auto& before = history.anchorBudget;
    const auto& after = history.budget;
    if (!validThermalInterval(history.anchor, clock) ||
        (time::areSimulationClocksEqual(history.anchor, {}) && before != ThermalBudget{}) ||
        !cumulative(before.absorbed, after.absorbed) || !cumulative(before.emitted, after.emitted) ||
        !cumulative(before.radiogenic, after.radiogenic)) {
        return false;
    }
    if (time::areSimulationClocksEqual(history.anchor, clock)) {
        return history.appliedEnergyCounts.empty() && history.appliedSurfaceMassCounts.empty() && before == after;
    }
    return history.appliedEnergyCounts.size() == silicateIntervals * grid.totalCellCount &&
           history.appliedSurfaceMassCounts.size() == grid.totalCellCount;
}

bool matchesSurface(const world::MaterialInventory& inventory, const HydrostaticProfile& profile,
                    std::span<const world::QuantityCount> changes, const ThermalHistory& history) {
    const auto& grid = *inventory.grid;
    const double base = grid.sphericalRadiiMeters[silicateIntervals - 1];
    const double radius = grid.planetRadiusMeters;
    const auto sample = sampleHydrostaticProfile(profile, std::midpoint(base, radius));
    if (!sample || !(sample->referenceDensityKilogramsPerCubicMeter > 0.)) {
        return false;
    }
    for (std::size_t cell = 0; cell < changes.size(); ++cell) {
        const auto height = [&](world::QuantityCount change) {
            return surfaceHeightMeters(radius, grid.cellAreasSquareMeters[cell],
                                       sample->referenceDensityKilogramsPerCubicMeter,
                                       world::massKilograms({.mass = change}));
        };
        const auto current = height(changes[cell]);
        if (!current || *current != inventory.surfaceDisplacementsMeters[cell] ||
            2. * std::abs(*current) > radius - base) {
            return false;
        }
        if (!history.appliedSurfaceMassCounts.empty()) {
            // Both the opening and reference masses were checked positive in the plane scan.
            const auto opening = height(changes[cell] - history.appliedSurfaceMassCounts[cell]);
            if (!opening || !(2. * std::abs(*opening) <= radius - base)) {
                return false;
            }
        }
    }
    return true;
}

bool matchesBudget(ThermalAmount change, const ThermalBudget& budget) {
    auto expected = budget.absorbed;
    return subtractThermalAmount(expected, budget.emitted) && addThermalAmount(expected, budget.radiogenic) &&
           expected == change;
}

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
    return validatedPlanetProfile(inventory, {}, {});
}

std::optional<HydrostaticProfile> validatedPlanetProfile(const world::MaterialInventory& inventory,
                                                         time::SimulationClock clock, const ThermalHistory& history) {
    const auto definitions = initialMaterialCatalog();
    const auto& compositions = recipes();
    if (!inventory.grid || !validHistory(*inventory.grid, clock, history) ||
        inventory.definitions.size() != definitions.size() || inventory.compositions.size() != compositions.size() ||
        inventory.events.size() != 1 || inventory.events.front() != originEvent || !inventory.remainders.empty() ||
        !inventory.layouts.empty() || !inventory.movingParts.empty() || !inventory.partIndex.empty() ||
        !inventory.partition.empty() || !inventory.faceContinuation.remainders.empty() ||
        !inventory.faceContinuation.nextOutlet.empty() || !inventory.history.empty() || inventory.lastTransferInstant ||
        !inventory.massResiduals.empty() || !world::validSurfaceDisplacements(inventory)) {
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
    const auto& grid = *inventory.grid;
    const bool initialState = time::areSimulationClocksEqual(clock, {});
    if (inventory.surfaceDisplacementsMeters.size() != (initialState ? 0 : grid.totalCellCount) ||
        grid.cellAreasSquareMeters.size() != grid.totalCellCount) {
        return {};
    }
    std::vector<HydrostaticMassCount> masses(grid.sphericalRadiiMeters.size());
    // The whole shell exceeds a signed local counter. Reduce differences
    // from assembly and retain them until the reference density is known.
    std::vector<world::QuantityCount> changes(inventory.surfaceDisplacementsMeters.size());
    world::QuantityCount surfaceChange{};
    world::QuantityCount anchorSurfaceChange{};
    // Initial offsets sum to zero separately for each material. Subtract the
    // homogeneous portions to measure the exact change at both endpoints.
    ThermalAmount metalChange{};
    ThermalAmount silicateChange{};
    ThermalAmount anchorChange{};
    const bool initialAnchor = time::areSimulationClocksEqual(history.anchor, {});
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
        if (balance.mass <= 0 || balance.momentum != initial.balance.momentum || balance.internalEnergy <= 0 ||
            portion.composition != initial.composition || portion.origin != address ||
            portion.originEvent != initial.originEvent || portion.identifier != nextIdentifier++ ||
            portion.entrySide != initial.entrySide || portion.throughSide != initial.throughSide ||
            portion.donorRadialIndex != 0 || portion.entryRadialIndex != 0 ||
            portion.transportedVolumeCubicMeters != 0.) {
            return false;
        }
        const bool metal = initial.composition == assembly::metal;
        const auto [column, row, plane] = address.root;
        if (!metal && !initialState && plane == grid.transitionIntervals + silicateIntervals - 1) {
            const auto cell = world::surfaceIndex(grid.panelWidth, address.block, column, row);
            auto opening = balance.mass;
            if (!history.appliedSurfaceMassCounts.empty() &&
                (__builtin_sub_overflow(balance.mass, history.appliedSurfaceMassCounts.at(cell), &opening) ||
                 opening <= 0)) {
                return false;
            }
            const auto difference = opening - initial.balance.mass;
            changes.at(cell) = balance.mass - initial.balance.mass;
            if ((initialAnchor && difference != 0) ||
                __builtin_add_overflow(anchorSurfaceChange, difference, &anchorSurfaceChange) ||
                __builtin_add_overflow(surfaceChange, changes[cell], &surfaceChange)) {
                return false;
            }
        } else if (balance.mass != initial.balance.mass) {
            return false;
        }
        auto anchorEnergy = balance.internalEnergy;
        if (!metal && !history.appliedEnergyCounts.empty()) {
            const auto cell = world::surfaceIndex(grid.panelWidth, address.block, column, row);
            const auto index = (plane - grid.transitionIntervals) * grid.totalCellCount + cell;
            if (__builtin_sub_overflow(balance.internalEnergy, history.appliedEnergyCounts.at(index), &anchorEnergy) ||
                anchorEnergy <= 0) {
                return false;
            }
        }
        const auto deviation = anchorEnergy - initial.balance.internalEnergy;
        if (metal || initialAnchor) {
            const auto limit =
                (initial.balance.mass / assembly::massCountsPerUnit) * maximumEnergyDeviationJoulesPerKilogram;
            if (deviation < -limit || deviation > limit) {
                return false;
            }
        }
        if (metal) {
            return addThermalCounts(metalChange, deviation);
        }
        return addThermalCounts(anchorChange, deviation) &&
               addThermalCounts(silicateChange, balance.internalEnergy - initial.balance.internalEnergy);
    };
    if (!assembly::visitInitialPortions(grid, std::nullopt, matches) || nextIdentifier != inventory.nextIdentifier ||
        surfaceChange != 0 || anchorSurfaceChange != 0 || metalChange != ThermalAmount{} ||
        !matchesBudget(silicateChange, history.budget) || !matchesBudget(anchorChange, history.anchorBudget)) {
        return {};
    }
    auto profile = integrateHydrostaticShells(grid, masses);
    if (profile && !initialState && !matchesSurface(inventory, *profile, changes, history)) {
        return {};
    }
    return profile;
}

} // namespace derivean::simulation::planet
