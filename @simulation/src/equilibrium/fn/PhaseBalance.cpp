#include "equilibrium/fn/PhaseBalance.hpp"

#include "chemistry/constant/StandardState.hpp"
#include "equilibrium/fn/RegularSolution.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::equilibrium::detail {
namespace {

bool readStates(const Problem& problem, double pressure, double temperature, std::vector<MolarState>& states) {
    states.assign(problem.model.species.size(), {});
    return pressure > 0. && temperature > 0. && std::isfinite(pressure) && std::isfinite(temperature) &&
           problem.model.evaluate(pressure, temperature, states) &&
           std::ranges::all_of(states, [](const MolarState& state) {
               return std::isfinite(state.gibbsJoulesPerMole) && state.volumeCubicMetersPerMole > 0. &&
                      std::isfinite(state.volumeCubicMetersPerMole) && std::isfinite(state.internalEnergyJoulesPerMole);
           });
}

// Logarithmic coordinates preserve positive pressure and temperature. Only
// derivatives of the endmember volumes and energies need numerical differences.
// Try one side at a calibrated boundary, and never query through a fallback law.
bool thermalResponse(const Problem& problem, const Vector& variables, Evaluation& point, std::size_t column) {
    constexpr double increment = 6.e-6; // Around cube root of binary64 epsilon for centred differences.
    const std::size_t volumeRow = problem.elements.size();
    const auto sample = [&](double change, auto& values) {
        const double factor = std::exp(change);
        return readStates(problem, point.pressurePascals * (column == volumeRow ? factor : 1.),
                          point.temperatureKelvin * (column == volumeRow ? 1. : factor), values);
    };
    std::vector<MolarState> above, below;
    const bool positive = sample(increment, above);
    const bool negative = sample(-increment, below);
    if (!positive && !negative) {
        return false;
    }
    point.oneSidedResponse[column - volumeRow] = !positive || !negative;
    const double interval = positive && negative ? 2. * increment : increment;
    double volumeResponse = 0.;
    double energyResponse = 0.;
    for (std::size_t phase = 0; phase < problem.phases.size(); ++phase) {
        for (const auto species : problem.phases[phase]) {
            const auto& first = negative ? below[species] : point.states[species];
            const auto& last = positive ? above[species] : point.states[species];
            const double quantity = point.fractions[species] * variables[problem.targets.size() + phase];
            volumeResponse += quantity * (last.volumeCubicMetersPerMole - first.volumeCubicMetersPerMole) /
                              (interval * problem.volumePerAtomMole);
            energyResponse += quantity * (last.internalEnergyJoulesPerMole - first.internalEnergyJoulesPerMole) /
                              (interval * problem.energyScale);
        }
    }
    point.fixedCompositionResponse[0][column - volumeRow] = volumeResponse;
    point.fixedCompositionResponse[1][column - volumeRow] = energyResponse;
    point.derivative[volumeRow][column] += volumeResponse;
    point.derivative[volumeRow + 1][column] += energyResponse;
    return true;
}

// Eliminating the ideal solution mole fractions from the stationarity
// conditions (Gordon & McBride 1994, 2.7–2.11) gives the phase stability test
// log(sum(exp(atoms * potentials - g/RT))) <= 0, with equality at coexistence.
double composition(const Problem& problem, const Vector& variables, Evaluation& point, std::size_t phase,
                   SolutionMaximum* solution) {
    const double thermalEnergy = chemistry::gasConstantJoulesPerMoleKelvin * point.temperatureKelvin;
    const auto& members = problem.phases[phase];
    double peak = -std::numeric_limits<double>::infinity();
    for (const auto species : members) {
        double value = -point.states[species].gibbsJoulesPerMole / thermalEnergy;
        const auto& atoms = problem.model.species[species].atomsPerMolecule;
        for (std::size_t index = 0; index < problem.elements.size(); ++index) {
            value += atoms[problem.elements[index]] * variables[index];
        }
        point.fractions[species] = value;
        peak = std::max(peak, value);
    }
    if (solution) {
        *solution = regularSolution(*problem.model.interaction, point, members);
        return solution->score;
    }
    double sum = 0.;
    for (const auto species : members) {
        const double relative = std::exp(point.fractions[species] - peak);
        point.fractions[species] = relative;
        sum += relative;
    }
    for (const auto species : members) {
        point.fractions[species] /= sum;
    }
    return peak + std::log(sum);
}

bool phaseBalance(const Problem& problem, const Vector& variables, Evaluation& point, std::size_t phase,
                  bool differentiate) {
    const auto count = problem.targets.size();
    const auto amount = count + phase;
    const auto slack = amount + problem.phases.size();
    const double relativeAmount = variables[amount];
    const auto& members = problem.phases[phase];
    const bool interacting =
        problem.model.interaction && problem.model.species[members.front()].phase == problem.model.interaction->phase;
    SolutionMaximum solution;
    point.residual[amount] =
        composition(problem, variables, point, phase, interacting ? &solution : nullptr) + variables[slack];
    if (!std::isfinite(point.residual[amount])) {
        return false;
    }
    if (relativeAmount > 0. && solution.ambiguous) {
        point.ambiguousSolution = true;
    }
    point.residual[slack] = relativeAmount * variables[slack];
    const double thermalEnergy = chemistry::gasConstantJoulesPerMoleKelvin * point.temperatureKelvin;
    Vector contribution(count), slope(count);
    std::array<Vector, 3> contributions, slopes;
    for (std::size_t indexInPhase = 0; indexInPhase < members.size(); ++indexInPhase) {
        const auto member = members[indexInPhase];
        const auto& atoms = problem.model.species[member].atomsPerMolecule;
        for (std::size_t index = 0; index < problem.elements.size(); ++index) {
            slope[index] = contribution[index] = atoms[problem.elements[index]];
        }
        if (problem.volumePerAtomMole > 0.) {
            const auto& state = point.partial[member];
            const double flowWork = point.pressurePascals * state.volumeCubicMetersPerMole;
            contribution[count - 2] = state.volumeCubicMetersPerMole / problem.volumePerAtomMole;
            contribution[count - 1] = state.internalEnergyJoulesPerMole / problem.energyScale;
            // d(g/RT) = (pV d log p - H d log T) / RT per mole.
            slope[count - 2] = -flowWork / thermalEnergy;
            slope[count - 1] = (state.internalEnergyJoulesPerMole + flowWork) / thermalEnergy;
        }
        if (interacting && differentiate) {
            contributions[indexInPhase] = contribution;
            slopes[indexInPhase] = slope;
        }
        const double fraction = point.fractions[member];
        for (std::size_t row = 0; row < count; ++row) {
            const double weighted = fraction * contribution[row];
            point.residual[row] += relativeAmount * weighted;
            if (differentiate) {
                point.derivative[row][amount] += weighted;
                point.derivative[amount][row] += fraction * slope[row];
                if (!interacting && weighted != 0.) {
                    for (std::size_t column = 0; column < count; ++column) {
                        point.derivative[row][column] += relativeAmount * weighted * slope[column];
                    }
                }
            }
        }
    }
    if (differentiate) {
        // Subtract the product of means to differentiate the normalized fractions.
        for (std::size_t row = 0; row < count; ++row) {
            for (std::size_t column = 0; column < count; ++column) {
                if (interacting) {
                    for (std::size_t first = 0; first < 3; ++first) {
                        for (std::size_t second = 0; second < 3; ++second) {
                            point.derivative[row][column] += relativeAmount * contributions[first][row] *
                                                             solution.derivative[first][second] *
                                                             slopes[second][column];
                        }
                    }
                } else {
                    point.derivative[row][column] -=
                        relativeAmount * point.derivative[row][amount] * point.derivative[amount][column];
                }
            }
        }
        point.derivative[amount][slack] = 1.;
        point.derivative[slack][amount] = variables[slack];
        point.derivative[slack][slack] = relativeAmount;
    }
    return true;
}

} // namespace

bool evaluate(const Problem& problem, const Vector& variables, Evaluation& point, bool differentiate) {
    const auto count = problem.elements.size();
    const bool thermal = problem.volumePerAtomMole > 0.;
    point.pressurePascals = problem.pressurePascals * (thermal ? std::exp(variables[count]) : 1.);
    point.temperatureKelvin = problem.temperatureKelvin * (thermal ? std::exp(variables[count + 1]) : 1.);
    if ((thermal || point.states.empty()) &&
        !readStates(problem, point.pressurePascals, point.temperatureKelvin, point.states)) {
        return false;
    }
    point.partial = point.states;
    point.ambiguousSolution = false;
    point.fractions.assign(problem.model.species.size(), 0.);
    point.residual.resize(variables.size());
    if (differentiate) {
        point.derivative.assign(variables.size(), Vector(variables.size()));
    }
    std::ranges::transform(problem.targets, point.residual.begin(), [](double value) {
        return -value;
    });
    for (std::size_t phase = 0; phase < problem.phases.size(); ++phase) {
        if (!phaseBalance(problem, variables, point, phase, differentiate)) {
            return false;
        }
    }
    return (!differentiate || !thermal ||
            (thermalResponse(problem, variables, point, count) &&
             thermalResponse(problem, variables, point, count + 1))) &&
           std::ranges::all_of(point.residual, [](double value) {
               return std::isfinite(value);
           });
}

} // namespace derivean::simulation::equilibrium::detail
