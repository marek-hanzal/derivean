#include "hydrostatic/fn/PhaseBranches.hpp"
#include <cmath>
#include <format>

namespace derivean::simulation::hydrostatic {
namespace {
RadialError multipleEquilibria(const RadialShell& shell, double firstPressurePascals, RadialDiagnostics diagnostics) {
    auto reason = std::format("Distinct hydrostatic equilibria at {} and {} Pa without a resolving constraint",
                              firstPressurePascals, shell.pressurePascals);
    thermodynamics::ThermodynamicError ambiguity{thermodynamics::ThermodynamicFailure::ambiguousState, reason};
    for (const auto& component : shell.components) {
        ambiguity.components.push_back(component.component);
    }
    return {RadialFailure::materialFailure,
            std::move(reason),
            shell.innerMassFraction,
            shell.outerMassFraction,
            shell.pressurePascals,
            shell.temperatureKelvin,
            diagnostics,
            std::move(ambiguity)};
}

std::unexpected<RadialError> exhausted(const RadialShell& shell, RadialDiagnostics diagnostics) {
    return std::unexpected(RadialError{
        RadialFailure::iterationLimit, "No remaining hydrostatic iterations to resolve a possible second equilibrium",
        shell.innerMassFraction, shell.outerMassFraction, shell.pressurePascals, shell.temperatureKelvin, diagnostics});
}

// Search strictly inside the pressure interval. The face can lie outside the occupied
// domain even though the material point and a nearby alternate branch are supported.
std::pair<double, PhaseProbe> probePressure(const ShellTrial& trial, const MaterialRequest& request, double face) {
    std::pair<double, PhaseProbe> supported{request.pressurePascals, PhaseProbe::unavailable};
    const double current = request.pressurePascals;
    const bool constrained =
        request.constraints.internalEnergyJoules.has_value() || !request.constraints.liquidMassFractions.empty();
    // A wide interval can contain more than one crossing and return to the same side.
    // Include the midpoint of the nearer half before ruling out a second start.
    bool first = true;
    for (;;) {
        const double probe = std::midpoint(current, face);
        if (probe == current || probe == face) {
            return supported;
        }
        const auto result = trial.differentPhase(request, probe);
        if (result == PhaseProbe::alternative) {
            return {probe, result};
        }
        if (result == PhaseProbe::unchanged && supported.second == PhaseProbe::unavailable) {
            supported = {probe, result};
        }
        // A constrained equilibrium may exist at only one isobar. Do not bisect
        // all the way back to that same pressure looking for an auxiliary trial.
        if (!first && (result == PhaseProbe::unchanged || constrained)) {
            return supported;
        }
        first = false;
        face = probe;
    }
}

// Bound the final correction plus one acceptance interval in pascals. The residual
// is relative to the integrated target, so target <= material pressure / (1 - residual).
double pressureUncertainty(const RadialSolution& solution, std::size_t index, double tolerance) {
    const double residual = solution.diagnostics.maximumRelativePressureError;
    return solution.shells[index].pressurePascals * ((residual + tolerance) / (1 - residual));
}

std::expected<bool, RadialError> compareEquilibria(RadialIteration& iteration) {
    const auto& solution = iteration.solution;
    const auto& original = *iteration.phaseReference;
    const double tolerance = iteration.input.relativeTolerance;
    std::optional<std::size_t> affected;
    double largestVolumeChange = 0;
    for (std::size_t index = 0; index < solution.shells.size(); ++index) {
        const auto& first = original.shells[index];
        const auto& second = solution.shells[index];
        const double difference = std::abs(first.pressurePascals - second.pressurePascals);
        if (difference >
            pressureUncertainty(original, index, tolerance) + pressureUncertainty(solution, index, tolerance)) {
            // The changed density is local, whereas the pressure response can propagate through the entire body.
            const double change = std::abs(first.volumeCubicMeters - second.volumeCubicMeters) /
                                  std::max(first.volumeCubicMeters, second.volumeCubicMeters);
            if (!affected || change > largestVolumeChange) {
                affected = index;
                largestVolumeChange = change;
            }
        }
    }
    if (affected) {
        return std::unexpected(multipleEquilibria(solution.shells[*affected],
                                                  original.shells[*affected].pressurePascals, solution.diagnostics));
    }
    return finishBranchTrial(iteration);
}
} // namespace

std::expected<bool, RadialError> finishBranchTrial(RadialIteration& iteration) {
    const auto iterations = iteration.solution.diagnostics.iterations;
    if (iteration.outwardProbes.empty()) {
        iteration.solution = std::move(*iteration.phaseReference);
        iteration.solution.diagnostics.iterations = iterations;
        iteration.phaseReference.reset();
        return true;
    }
    iteration.solution = *iteration.phaseReference;
    iteration.solution.diagnostics.iterations = iterations;
    if (iterations >= iteration.input.maximumIterations) {
        return exhausted(iteration.solution.shells[iteration.outwardProbes.front().first],
                         iteration.solution.diagnostics);
    }
    for (const auto& [index, pressurePascals] : iteration.outwardProbes) {
        iteration.solution.shells[index].pressurePascals = pressurePascals;
    }
    iteration.outwardProbes.clear();
    return false;
}

std::expected<bool, RadialError> checkPhaseBranches(RadialIteration& iteration, std::span<const ShellTrial> trials) {
    if (iteration.phaseReference) {
        return compareEquilibria(iteration);
    }
    auto& solution = iteration.solution;
    // Changing one shell alone leaves its neighbours at the original compression. The next
    // gravity sweep can then return to the first branch before the neighbours respond.
    bool inward = false;
    bool outward = false;
    std::vector<std::pair<std::size_t, double>> inwardProbes;
    std::vector<std::pair<std::size_t, double>> outwardProbes;
    for (std::size_t index = 0; index < trials.size(); ++index) {
        const auto& trial = trials[index];
        if (!trial.differentPhase) {
            continue;
        }
        const auto& shell = solution.shells[index];
        const auto request = shellRequest(shell, *trial.layer);
        const auto [innerPressure, inner] = probePressure(trial, request, shell.innerPressurePascals);
        const auto [outerPressure, outer] = probePressure(trial, request, shell.outerPressurePascals);
        if (inner != PhaseProbe::unavailable) {
            inwardProbes.emplace_back(index, innerPressure);
        }
        if (outer != PhaseProbe::unavailable) {
            outwardProbes.emplace_back(index, outerPressure);
            // Report the transition that required this replay if the inward solve exhausts the budget.
            if (!outward && outer == PhaseProbe::alternative) {
                std::swap(outwardProbes.front(), outwardProbes.back());
            }
        }
        inward = inward || inner == PhaseProbe::alternative;
        outward = outward || outer == PhaseProbe::alternative;
        if ((inward || outward) && solution.diagnostics.iterations >= iteration.input.maximumIterations) {
            return exhausted(shell, solution.diagnostics);
        }
    }
    if (!inward && !outward) {
        return true;
    }
    iteration.phaseReference = solution;
    if (outward) {
        iteration.outwardProbes = std::move(outwardProbes);
    }
    if (!inward) {
        return finishBranchTrial(iteration);
    }
    for (const auto& [index, pressurePascals] : inwardProbes) {
        solution.shells[index].pressurePascals = pressurePascals;
    }
    return false;
}
} // namespace derivean::simulation::hydrostatic
