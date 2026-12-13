#include "planet/fn/ChemicalBalance.hpp"
#include "world-material/fn/Inventory.hpp"

#include "atmosphere/fn/FormationEnthalpy.hpp"
#include "atmosphere/fn/GasColumnMoles.hpp"
#include "chemistry/fn/OxideAmounts.hpp"
#include "gravity/fn/GravityAt.hpp"
#include "magma/fn/ConservesMantleInventory.hpp"
#include "magma/fn/RefreshMagmaOcean.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-volume/fn/Coordinates.hpp"

#include <cmath>
#include <numeric>

namespace derivean::simulation::planet {
namespace {

double sum(const chemistry::ElementMasses& masses) noexcept {
    return std::accumulate(masses.begin(), masses.end(), 0.);
}

// Same relative bound as the silicate reduction. Compare each element within
// its reservoir so a missing trace stock cannot hide behind the mass of iron.
bool closes(double actual, double expected) noexcept {
    return actual >= 0. && std::isfinite(expected) && std::abs(actual - expected) <= 1.e-11 * expected;
}

bool readPrecursor(const formation::PrecursorBody& body, ChemicalBalance::AtomMoles& atoms) noexcept {
    if (!(body.massKilograms > 0.) ||
        !closes(sum(body.metalElements) + sum(body.silicateElements), body.massKilograms)) {
        return false;
    }
    for (std::size_t index = 0; index < atoms.size(); ++index) {
        const double metal = body.metalElements[index];
        const double silicate = body.silicateElements[index];
        atoms[index] = (metal + silicate) / chemistry::kilogramsPerMole[index];
        if (metal < 0. || silicate < 0. || !std::isfinite(atoms[index])) {
            return false;
        }
    }
    return true;
}

// Inspect the whole directory independently of the radial reduction. The current
// thermal law only accounts for stationary silicate in the declared pressure layers.
// An additional owner must never disappear into the tolerance of a global sum.
bool coversAllOwners(const world::MaterialInventory& inventory, const magma::MagmaOcean& ocean) {
    for (const auto& entry : inventory.movingParts) {
        if (!entry.second.portions.empty()) {
            return false;
        }
    }
    const auto& grid = *inventory.grid;
    const auto count = world::intervalCount(grid, 0, 2);
    std::vector<bool> covered(count);
    for (const auto& layer : ocean.layers) {
        if (layer.radialIndex >= count || covered[layer.radialIndex]) {
            return false;
        }
        covered[layer.radialIndex] = true;
    }

    for (std::uint32_t block = 0; block <= world::centerBlock; ++block) {
        for (std::uint32_t plane = 0; plane < world::intervalCount(grid, block, 2); ++plane) {
            if (block != world::centerBlock && covered[plane]) {
                continue;
            }
            if (const auto stored = world::readBlock(inventory, block, plane); stored && !stored->portions.empty()) {
                return false;
            }
        }
    }
    return true;
}

// Rebuild the same local states the loader must recover. A tiny unsupported
// owner or wrong reference cannot be detected from planetary totals.
bool matchesReducedElements(const world::MaterialInventory& inventory, const magma::MagmaOcean& ocean) {
    auto recovered = ocean;
    return magma::refreshMagmaOcean(recovered, inventory) &&
           recovered.internalEnergyJoules == ocean.internalEnergyJoules && recovered.elements == ocean.elements;
}

} // namespace

std::optional<ChemicalBalance> chemicalBalance(const PlanetMaterials& materials) {
    auto result = chemicalBalanceAfterRefresh(materials);
    if (!result || !matchesReducedElements(*materials.inventory, materials.magmaOcean)) {
        return {};
    }
    return result;
}

std::optional<ChemicalBalance> chemicalBalanceAfterRefresh(const PlanetMaterials& materials) {
    auto result = chemistryFromReadings(materials);
    if (!result || !coversAllOwners(*materials.inventory, materials.magmaOcean)) {
        return {};
    }
    return result;
}

std::optional<ChemicalBalance> chemistryFromReadings(const PlanetMaterials& materials) noexcept {
    const auto& target = materials.preImpact.target;
    const auto& impactor = materials.preImpact.impactor;
    const auto& rock = materials.magmaOcean;
    ChemicalBalance result;
    if (!readPrecursor(target, result.target) || !readPrecursor(impactor, result.impactor) ||
        !closes(sum(rock.elements), rock.silicateMassKilograms) || !materials.inventory || !materials.inventory->grid ||
        materials.atmosphere.columns.size() != materials.inventory->grid->totalCellCount) {
        return {};
    }
    const auto& grid = *materials.inventory->grid;
    const auto totals = atmosphere::gasColumnMoles(
        materials.atmosphere, grid.cellAreasSquareMeters,
        gravity::gravityAt(grid.planetRadiusMeters, target.massKilograms + impactor.massKilograms));
    const auto reference = totals ? atmosphere::standardFormationEnthalpyJoules(*totals) : std::nullopt;
    if (!reference || !magma::conservesHeating(rock, materials.impactBudget, materials.atmosphere)) {
        return {};
    }
    result.gasMoles = *totals;
    result.standardGasFormationEnthalpyJoules = *reference;
    const auto& gas = materials.atmosphere.elements;
    const auto equivalents = chemistry::oxideAmounts(rock.elements);
    if (!equivalents) {
        return {};
    }
    const auto oxygen = chemistry::oxygenBudget(*equivalents);
    const auto restored = chemistry::elementMasses(*equivalents);
    if (!oxygen || !restored) {
        return {};
    }
    result.equivalents = *equivalents;
    result.oxygen = *oxygen;
    for (std::size_t index = 0; index < chemistry::elementCount; ++index) {
        const double metal = materials.liquidCore.elements[index];
        if (!closes(metal, target.metalElements[index] + impactor.metalElements[index]) ||
            !closes((*restored)[index], rock.elements[index]) ||
            !closes(rock.elements[index] + gas[index],
                    target.silicateElements[index] + impactor.silicateElements[index])) {
            return {};
        }
        const double mass = chemistry::kilogramsPerMole[index];
        result.gas[index] = gas[index] / mass;
        result.metal[index] = metal / mass;
        result.silicate[index] = rock.elements[index] / mass;
        if (!closes(result.metal[index] + result.silicate[index] + result.gas[index],
                    result.target[index] + result.impactor[index])) {
            return {};
        }
    }
    return result;
}

} // namespace derivean::simulation::planet
