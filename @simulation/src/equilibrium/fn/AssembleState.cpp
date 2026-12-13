#include "equilibrium/fn/AssembleState.hpp"

#include "chemistry/constant/MolarMass.hpp"
#include "chemistry/constant/StandardState.hpp"

#include <cmath>
#include <numeric>

namespace derivean::simulation::equilibrium::detail {

std::optional<State> assembleState(const Problem& problem, const Vector& variables, const Evaluation& point) {
    State state;
    state.pressurePascals = point.pressurePascals;
    state.temperatureKelvin = point.temperatureKelvin;
    state.speciesMoles.resize(problem.model.species.size());
    Amounts recovered{};
    const double thermalEnergy = chemistry::gasConstantJoulesPerMoleKelvin * state.temperatureKelvin;
    for (std::size_t phase = 0; phase < problem.phases.size(); ++phase) {
        const double moles = variables[problem.targets.size() + phase] * problem.atomMoles;
        if (moles == 0.) {
            continue;
        }
        PhaseStock stock;
        stock.phase = problem.model.species[problem.phases[phase].front()].phase;
        for (const auto member : problem.phases[phase]) {
            const double fraction = point.fractions[member];
            const double quantity = moles * fraction;
            if (quantity == 0.) {
                continue;
            }
            if (!(quantity > 0.)) {
                return {};
            }
            const auto& properties = point.partial[member];
            state.speciesMoles[member] = quantity;
            stock.volumeCubicMeters += quantity * properties.volumeCubicMetersPerMole;
            stock.internalEnergyJoules += quantity * properties.internalEnergyJoulesPerMole;
            state.gibbsJoules += quantity * (properties.gibbsJoulesPerMole + thermalEnergy * std::log(fraction));
            const auto& counts = problem.model.species[member].atomsPerMolecule;
            for (std::size_t element = 0; element < counts.size(); ++element) {
                const double amount = quantity * counts[element];
                recovered[element] += amount;
                stock.elementMassesKilograms[element] += amount * chemistry::kilogramsPerMole[element];
            }
        }
        stock.massKilograms =
            std::accumulate(stock.elementMassesKilograms.begin(), stock.elementMassesKilograms.end(), 0.);
        stock.enthalpyJoules = stock.internalEnergyJoules + state.pressurePascals * stock.volumeCubicMeters;
        if (!(stock.massKilograms > 0. && stock.volumeCubicMeters > 0. && std::isfinite(stock.enthalpyJoules))) {
            return {};
        }
        state.massKilograms += stock.massKilograms;
        state.volumeCubicMeters += stock.volumeCubicMeters;
        state.internalEnergyJoules += stock.internalEnergyJoules;
        state.phases.push_back(stock);
    }
    for (std::size_t element = 0; element < recovered.size(); ++element) {
        if (!(std::abs(recovered[element] - problem.atoms[element]) <= 1.e-11 * problem.atoms[element])) {
            return {};
        }
    }
    state.enthalpyJoules = state.internalEnergyJoules + state.pressurePascals * state.volumeCubicMeters;
    if (state.phases.empty() || !std::isfinite(state.massKilograms) || !std::isfinite(state.volumeCubicMeters) ||
        !std::isfinite(state.enthalpyJoules) || !std::isfinite(state.gibbsJoules)) {
        return {};
    }
    for (auto& stock : state.phases) {
        stock.massFraction = stock.massKilograms / state.massKilograms;
        stock.volumeFraction = stock.volumeCubicMeters / state.volumeCubicMeters;
    }
    return state;
}

} // namespace derivean::simulation::equilibrium::detail
