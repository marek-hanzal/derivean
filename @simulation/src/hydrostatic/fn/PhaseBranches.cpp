#include "hydrostatic/fn/PhaseBranches.hpp"
#include <format>

namespace derivean::simulation::hydrostatic {
namespace {
RadialError multipleEquilibria(const RadialShell& shell, double firstPressurePascals, RadialDiagnostics diagnostics) {
    auto reason = std::format("Distinct hydrostatic phases at {} and {} Pa without a resolving constraint",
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
} // namespace

void retainPhaseReference(RadialIteration& iteration) {
    const auto iterations = iteration.solution.diagnostics.iterations;
    iteration.solution = std::move(*iteration.phaseReference);
    iteration.solution.diagnostics.iterations = iterations;
    iteration.phaseReference.reset();
}

std::expected<bool, RadialError> checkPhaseBranches(RadialIteration& iteration, std::span<const ShellTrial> trials) {
    auto& solution = iteration.solution;
    const bool comparing = iteration.phaseReference.has_value();
    for (std::size_t index = 0; index < trials.size(); ++index) {
        const auto& trial = trials[index];
        if (!trial.differentPhase) {
            continue;
        }
        auto& shell = solution.shells[index];
        const auto request = shellRequest(shell, *trial.layer);
        if (comparing) {
            const double original = iteration.phaseReference->shells[index].pressurePascals;
            if (trial.differentPhase(request, original)) {
                return std::unexpected(multipleEquilibria(shell, original, solution.diagnostics));
            }
            continue;
        }

        // A probe only selects a starting pressure. Require a second complete mechanical
        // equilibrium before diagnosing ambiguity. Never sample the vacuum itself.
        for (const double face : {shell.innerPressurePascals, shell.outerPressurePascals}) {
            const double probe = std::midpoint(shell.pressurePascals, face);
            if (probe == face || probe == shell.pressurePascals || !trial.differentPhase(request, probe)) {
                continue;
            }
            if (solution.diagnostics.iterations >= iteration.input.maximumIterations) {
                return std::unexpected(RadialError{
                    RadialFailure::iterationLimit,
                    "No remaining hydrostatic iterations to resolve a possible second phase", shell.innerMassFraction,
                    shell.outerMassFraction, shell.pressurePascals, shell.temperatureKelvin, solution.diagnostics});
            }
            if (!iteration.phaseReference) {
                iteration.phaseReference = solution;
            }
            shell.pressurePascals = probe;
            break;
        }
    }
    if (comparing) {
        retainPhaseReference(iteration);
    }
    return !iteration.phaseReference;
}
} // namespace derivean::simulation::hydrostatic
