#include "planet/fn/ChemicalBalance.hpp"

#include "atmosphere/fn/FormationEnthalpy.hpp"
#include "atmosphere/fn/GasColumnMoles.hpp"
#include "atmosphere/fn/GasElements.hpp"
#include "chemistry/fn/OxideAmounts.hpp"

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

} // namespace

std::optional<ChemicalBalance> chemicalBalance(const PlanetMaterials& materials) noexcept {
    const auto& target = materials.preImpact.target;
    const auto& impactor = materials.preImpact.impactor;
    const auto& rock = materials.magmaOcean;
    ChemicalBalance result;
    if (!readPrecursor(target, result.target) || !readPrecursor(impactor, result.impactor) ||
        !closes(sum(rock.elements), rock.silicateMassKilograms) || !materials.inventory || !materials.inventory->grid ||
        materials.atmosphere.columns.size() != materials.inventory->grid->totalCellCount) {
        return {};
    }
    const auto totals = atmosphere::gasColumnMoles(materials.atmosphere);
    const auto reference = totals ? atmosphere::standardFormationEnthalpyJoules(*totals) : std::nullopt;
    if (!reference) {
        return {};
    }
    result.gasMoles = *totals;
    result.standardGasFormationEnthalpyJoules = *reference;
    const auto gas = atmosphere::gasElements(*totals, 1.);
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
            !closes(gas[index], materials.atmosphere.elements[index]) ||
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
