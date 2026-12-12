#include "equilibrium/fn/EquilibriumIteration.hpp"

#include "chemistry/constant/StandardState.hpp"
#include "equilibrium/fn/PhaseBalance.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>

namespace derivean::simulation::equilibrium::detail {
namespace {

// Fill abundant elements first. Bound each new potential by the most
// favourable accessible species containing it. Starting near a trace
// activity avoids taking the exponential of a large formation energy.
bool initialize(const Problem& problem, Vector& variables, Evaluation& point) {
    const auto offset = problem.targets.size();
    const auto count = problem.phases.size();
    if (!evaluate(problem, variables, point, false)) {
        return false;
    }
    const double thermalEnergy = chemistry::gasConstantJoulesPerMoleKelvin * point.temperatureKelvin;
    for (std::size_t next = problem.elements.size(); next > 0; --next) {
        const auto element = problem.elements[next - 1];
        double bound = std::numeric_limits<double>::infinity();
        for (const auto& phase : problem.phases) {
            for (const auto species : phase) {
                const auto& atoms = problem.model.species[species].atomsPerMolecule;
                if (atoms[element] > 0. &&
                    std::none_of(problem.elements.begin(), problem.elements.begin() + next - 1, [&](std::size_t other) {
                        return atoms[other] > 0.;
                    })) {
                    double remaining = point.states[species].gibbsJoulesPerMole / thermalEnergy;
                    for (std::size_t index = next; index < problem.elements.size(); ++index) {
                        remaining -= variables[index] * atoms[problem.elements[index]];
                    }
                    bound = std::min(bound, (remaining + std::log(problem.targets[next - 1])) / atoms[element]);
                }
            }
        }
        if (std::isfinite(bound)) {
            variables[next - 1] = bound;
        }
    }
    if (!evaluate(problem, variables, point, false)) {
        return false;
    }
    for (std::size_t phase = 0; phase < count; ++phase) {
        double mean = 0.;
        for (const auto member : problem.phases[phase]) {
            const auto& formula = problem.model.species[member].atomsPerMolecule;
            mean += point.fractions[member] * std::accumulate(formula.begin(), formula.end(), 0.);
        }
        variables[offset + phase] = 1. / (mean * count);
        variables[offset + count + phase] = std::max(1., -point.residual[offset + phase]);
    }
    return true;
}

bool eliminate(std::vector<Vector>& matrix, Vector& right) {
    const auto count = right.size();
    for (std::size_t row = 0; row < count; ++row) {
        std::size_t pivot = row;
        for (std::size_t other = row + 1; other < count; ++other) {
            if (std::abs(matrix[other][row]) > std::abs(matrix[pivot][row])) {
                pivot = other;
            }
        }
        if (matrix[pivot][row] == 0.) {
            return false;
        }
        std::swap(matrix[row], matrix[pivot]);
        std::swap(right[row], right[pivot]);
        for (std::size_t other = row + 1; other < count; ++other) {
            const double weight = matrix[other][row] / matrix[row][row];
            if (weight != 0.) {
                for (std::size_t column = row + 1; column < count; ++column) {
                    matrix[other][column] -= weight * matrix[row][column];
                }
                right[other] -= weight * right[row];
            }
        }
    }
    for (std::size_t end = count; end > 0; --end) {
        const auto row = end - 1;
        for (std::size_t column = end; column < count; ++column) {
            right[row] -= matrix[row][column] * right[column];
        }
        right[row] /= matrix[row][row];
        if (!std::isfinite(right[row])) {
            return false;
        }
    }
    return true;
}

double squaredError(const Vector& residual, std::size_t slack, double centering) {
    double sum = 0.;
    for (std::size_t index = 0; index < residual.size(); ++index) {
        const double difference = residual[index] - (index >= slack ? centering : 0.);
        sum += difference * difference;
    }
    return sum;
}

bool converged(const Problem& problem, const Vector& variables, const Evaluation& point) {
    const auto firstPhase = problem.targets.size();
    const auto firstSlack = firstPhase + problem.phases.size();
    for (std::size_t row = 0; row < firstPhase; ++row) {
        const double tolerance = row < problem.elements.size() ? 5.e-12 * problem.targets[row] : 5.e-12;
        if (std::abs(point.residual[row]) > tolerance) {
            return false;
        }
    }
    for (std::size_t row = firstPhase; row < firstSlack; ++row) {
        if (std::abs(point.residual[row]) > 5.e-12 ||
            std::min(variables[row], variables[row + problem.phases.size()]) > 5.e-12) {
            return false;
        }
    }
    return true;
}

} // namespace

// Infeasible-start primal-dual Newton iteration (Boyd & Vandenberghe
// section 11.7). Complementarity couples a nonnegative amount per phase
// with its nonnegative stability margin. Pressure and temperature adjust
// in the same solve so finite latent heat can vary at fixed coexistence.
static bool iterate(const Problem& problem, Vector& variables, Evaluation& point) {
    const auto firstPhase = problem.targets.size();
    const auto firstSlack = firstPhase + problem.phases.size();
    Vector candidate(variables.size());
    Evaluation trial;
    if (problem.volumePerAtomMole == 0.) {
        trial.states = point.states;
    }
    for (unsigned iteration = 0; iteration < 160; ++iteration) {
        if (!evaluate(problem, variables, point, true)) {
            return false;
        }
        if (converged(problem, variables, point)) {
            // Drop the numerical interior amounts of unstable phases only
            // after rechecking closure, including trace element constraints.
            candidate = variables;
            for (std::size_t row = firstPhase; row < firstSlack; ++row) {
                if (variables[row + problem.phases.size()] > 5.e-12) {
                    candidate[row] = 0.;
                }
            }
            if (evaluate(problem, candidate, trial, problem.volumePerAtomMole > 0.) &&
                converged(problem, candidate, trial)) {
                variables.swap(candidate);
                point = std::move(trial);
                return true;
            }
        }
        const double centering =
            .1 * std::accumulate(point.residual.begin() + firstSlack, point.residual.end(), 0.) / problem.phases.size();
        Vector direction = point.residual;
        for (std::size_t index = 0; index < variables.size(); ++index) {
            direction[index] = (index >= firstSlack ? centering : 0.) - direction[index];
        }
        // Near a model boundary one out-of-domain component can stall
        // the entire line search. Alternate full Newton steps with steps
        // tangent to the boundary. All balances still enter the merit
        // function and the acceptance test, even on a restricted step.
        if (problem.volumePerAtomMole > 0. && iteration % 2 == 1) {
            for (std::size_t offset = 0; offset < point.oneSidedResponse.size(); ++offset) {
                if (point.oneSidedResponse[offset]) {
                    const auto column = problem.elements.size() + offset;
                    std::ranges::fill(point.derivative[column], 0.);
                    point.derivative[column][column] = 1.;
                    direction[column] = 0.;
                }
            }
        }
        if (!eliminate(point.derivative, direction)) {
            return false;
        }
        double step = 1.;
        for (std::size_t index = firstPhase; index < variables.size(); ++index) {
            if (direction[index] < 0.) {
                step = std::min(step, -.99 * variables[index] / direction[index]);
            }
        }
        const double initial = squaredError(point.residual, firstSlack, centering);
        for (;;) {
            if (step < std::numeric_limits<double>::epsilon()) {
                return false;
            }
            for (std::size_t index = 0; index < variables.size(); ++index) {
                candidate[index] = variables[index] + step * direction[index];
            }
            // Use a logarithmic damping for pressure steps. Exponentiating a
            // large relative correction near the low-compression limit
            // would overflow before entering the model's pressure range.
            const auto pressure = problem.elements.size();
            if (problem.volumePerAtomMole > 0.) {
                const double change = step * direction[pressure];
                candidate[pressure] = variables[pressure] + std::copysign(std::log1p(std::abs(change)), change);
            }
            if (evaluate(problem, candidate, trial, false) &&
                (squaredError(trial.residual, firstSlack, centering) <= initial * (1. - .01 * step) ||
                 converged(problem, candidate, trial))) {
                break;
            }
            step *= .5;
        }
        variables.swap(candidate);
    }
    return false;
}

bool equilibrate(const Problem& problem, Vector& variables, Evaluation& point) {
    if (problem.volumePerAtomMole > 0.) {
        // Establish chemical balance before releasing pressure and temperature.
        // At low pressure an incorrect solid fraction can change the volume by
        // much more than compression can accommodate within the entire domain.
        Problem fixed = problem;
        fixed.volumePerAtomMole = 0.;
        fixed.targets.resize(problem.elements.size());
        Vector start(variables.size() - 2);
        if (initialize(fixed, start, point) && iterate(fixed, start, point)) {
            std::copy_n(start.begin(), fixed.targets.size(), variables.begin());
            for (std::size_t index = fixed.targets.size(); index < start.size(); ++index) {
                variables[index + 2] = std::max(start[index], std::numeric_limits<double>::epsilon());
            }
            if (iterate(problem, variables, point)) {
                return true;
            }
        }
        // A different phase may be required for a latent-heat interval.
        // Restart with all phases in the interior of the feasible orthant.
        std::ranges::fill(variables, 0.);
    }
    return initialize(problem, variables, point) && iterate(problem, variables, point);
}

} // namespace derivean::simulation::equilibrium::detail
