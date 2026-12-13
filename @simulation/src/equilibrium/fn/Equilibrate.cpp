#include "equilibrium/fn/Equilibrate.hpp"

#include "chemistry/constant/StandardState.hpp"
#include "equilibrium/fn/AssembleState.hpp"
#include "equilibrium/fn/EquilibriumIteration.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>

namespace derivean::simulation::equilibrium {
namespace {

using detail::Evaluation;
using detail::Problem;
using detail::Vector;

bool assignPhases(Problem& problem) {
    std::vector<std::size_t> labels;
    for (std::size_t index = 0; index < problem.model.species.size(); ++index) {
        const auto& species = problem.model.species[index];
        bool possible = true;
        bool hasAtoms = false;
        for (std::size_t element = 0; element < problem.atoms.size(); ++element) {
            const double count = species.atomsPerMolecule[element];
            if (count < 0. || !std::isfinite(count)) {
                return false;
            }
            if (count > 0.) {
                hasAtoms = true;
                if (problem.atoms[element] == 0.) {
                    possible = false;
                }
            }
        }
        if (!hasAtoms) {
            return false;
        }
        if (possible) {
            const auto position = std::ranges::find(labels, species.phase) - labels.begin();
            if (position == std::ssize(labels)) {
                labels.push_back(species.phase);
                problem.phases.emplace_back();
            }
            problem.phases[static_cast<std::size_t>(position)].push_back(index);
        }
    }
    if (problem.model.interaction) {
        const auto label = problem.model.interaction->phase;
        const auto position = std::ranges::find(labels, label) - labels.begin();
        if (position == std::ssize(labels) || problem.phases[static_cast<std::size_t>(position)].size() != 3 ||
            std::ranges::count(problem.model.species, label, &Species::phase) != 3) {
            return false;
        }
    }
    return !problem.phases.empty();
}

bool addDirection(std::vector<Vector>& basis, std::vector<std::size_t>& pivots, Vector row) {
    const auto magnitude = [](double value) {
        return std::abs(value);
    };
    const double scale = std::abs(*std::ranges::max_element(row, {}, magnitude));
    for (std::size_t index = 0; index < basis.size(); ++index) {
        const double weight = row[pivots[index]];
        for (std::size_t column = 0; column < row.size(); ++column) {
            row[column] -= weight * basis[index][column];
        }
    }
    const auto pivot = std::ranges::max_element(row, {}, magnitude);
    const double divisor = *pivot;
    if (std::abs(divisor) <= scale * row.size() * std::numeric_limits<double>::epsilon()) {
        return false;
    }
    pivots.push_back(static_cast<std::size_t>(pivot - row.begin()));
    for (auto& coefficient : row) {
        coefficient /= divisor;
    }
    basis.push_back(std::move(row));
    return true;
}

// E.g. MgO, SiO2 and MgSiO3 have a redundant oxygen equation. Retain the
// rarest elements first and check every original balance after the solve.
bool independentRows(Problem& problem) {
    std::vector<std::size_t> order;
    for (std::size_t element = 0; element < problem.atoms.size(); ++element) {
        if (problem.atoms[element] > 0.) {
            order.push_back(element);
        }
    }
    std::ranges::stable_sort(order, {}, [&](std::size_t element) {
        return problem.atoms[element];
    });
    std::vector<Vector> basis;
    std::vector<std::size_t> pivots;
    for (const auto element : order) {
        Vector row(problem.model.species.size());
        for (const auto& phase : problem.phases) {
            for (const auto member : phase) {
                row[member] = problem.model.species[member].atomsPerMolecule[element];
            }
        }
        const double scale = std::ranges::max(row);
        if (!(scale > 0.)) {
            return false;
        }
        if (!addDirection(basis, pivots, std::move(row))) {
            continue;
        }
        problem.elements.push_back(element);
        problem.targets.push_back(problem.atoms[element] / problem.atomMoles);
    }
    if (problem.volumePerAtomMole > 0.) {
        problem.targets.push_back(1.);
        problem.targets.push_back(problem.energyPerAtomMole / problem.energyScale);
    }
    return !basis.empty();
}

// At coexistence the individual phase amounts must be constrained. At
// fixed pressure and temperature a tie between two pure phases of the same
// composition would otherwise imply an arbitrary fraction. Energy and
// volume can supply the missing constraints in a closed parcel.
bool determinate(const Problem& problem, const Vector& variables, const Evaluation& point) {
    std::vector<Vector> basis;
    std::vector<std::size_t> pivots;
    const auto count = problem.targets.size();
    if (problem.volumePerAtomMole > 0.) {
        // Check the physical constraints before eliminating species. The covariance
        // terms in the Newton matrix subtract nearly equal products and can create
        // a spurious pressure direction in a mixture of incompressible components.
        const auto elementCount = problem.elements.size();
        for (std::size_t balance = 0; balance < count; ++balance) {
            Vector row;
            for (std::size_t phase = 0; phase < problem.phases.size(); ++phase) {
                if (variables[count + phase] == 0.) {
                    continue;
                }
                for (const auto member : problem.phases[phase]) {
                    if (point.fractions[member] == 0.) {
                        continue;
                    }
                    if (balance < elementCount) {
                        row.push_back(problem.model.species[member].atomsPerMolecule[problem.elements[balance]]);
                    } else if (balance == elementCount) {
                        row.push_back(point.partial[member].volumeCubicMetersPerMole / problem.volumePerAtomMole);
                    } else {
                        row.push_back(point.partial[member].internalEnergyJoulesPerMole / problem.energyScale);
                    }
                }
            }
            if (balance >= elementCount) {
                const auto& response = point.fixedCompositionResponse[balance - elementCount];
                row.insert(row.end(), response.begin(), response.end());
            } else {
                row.resize(row.size() + 2);
            }
            // Atom constraints can become redundant when a phase is absent.
            // Both volume and energy must add a direction beyond them.
            if (!addDirection(basis, pivots, std::move(row)) && balance >= elementCount) {
                return false;
            }
        }
        basis.clear();
        pivots.clear();
    }
    for (std::size_t phase = 0; phase < problem.phases.size(); ++phase) {
        if (variables[count + phase] == 0.) {
            continue;
        }
        Vector direction(count);
        for (const auto member : problem.phases[phase]) {
            const auto& formula = problem.model.species[member].atomsPerMolecule;
            const double fraction = point.fractions[member];
            for (std::size_t index = 0; index < problem.elements.size(); ++index) {
                direction[index] += fraction * formula[problem.elements[index]];
            }
            if (problem.volumePerAtomMole > 0.) {
                direction[count - 2] +=
                    fraction * point.partial[member].volumeCubicMetersPerMole / problem.volumePerAtomMole;
                direction[count - 1] +=
                    fraction * point.partial[member].internalEnergyJoulesPerMole / problem.energyScale;
            }
        }
        if (!addDirection(basis, pivots, std::move(direction))) {
            return false;
        }
    }
    return true;
}

std::optional<State> solve(const Model& model, const Amounts& atoms, double pressure, double temperature, double volume,
                           double energy) {
    const double total = std::accumulate(atoms.begin(), atoms.end(), 0.);
    if (!model.evaluate || !(pressure > 0. && temperature > 0. && total > 0.) || !std::isfinite(total) ||
        !std::ranges::all_of(atoms, [](double quantity) {
            return quantity >= 0.;
        })) {
        return {};
    }
    const double scale = std::max(std::abs(energy / total), chemistry::gasConstantJoulesPerMoleKelvin * temperature);
    Problem problem{model, atoms, pressure, temperature, total, volume / total, energy / total, scale, {}, {}, {}};
    if (!std::isfinite(scale) || !std::isfinite(problem.volumePerAtomMole) ||
        (volume != 0. && !(problem.volumePerAtomMole > 0.)) || !assignPhases(problem) || !independentRows(problem)) {
        return {};
    }
    Vector variables(problem.targets.size() + 2 * problem.phases.size());
    Evaluation point;
    if (!detail::equilibrate(problem, variables, point) || point.ambiguousSolution ||
        !determinate(problem, variables, point)) {
        return {};
    }
    return detail::assembleState(problem, variables, point);
}

} // namespace

std::optional<State> solveAtPressureTemperature(const Model& model, const Amounts& amounts, double pressurePascals,
                                                double temperatureKelvin) {
    return solve(model, amounts, pressurePascals, temperatureKelvin, 0., 0.);
}

std::optional<State> solveAtVolumeEnergy(const Model& model, const Amounts& amounts, double volumeCubicMeters,
                                         double internalEnergyJoules, double pressureGuessPascals,
                                         double temperatureGuessKelvin) {
    if (!(volumeCubicMeters > 0.)) {
        return {};
    }
    return solve(model, amounts, pressureGuessPascals, temperatureGuessKelvin, volumeCubicMeters, internalEnergyJoules);
}

} // namespace derivean::simulation::equilibrium
