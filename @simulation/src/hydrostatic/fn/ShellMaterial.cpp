#include "hydrostatic/fn/ShellMaterial.hpp"
#include "hydrostatic/fn/PhaseBranches.hpp"
#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::hydrostatic {
std::expected<MaterialResponse, RadialError> evaluateShellMaterial(const RadialIteration& iteration,
                                                                   const RadialShell& shell,
                                                                   const MaterialRequest& request) {
    auto material = iteration.input.material(request);
    const auto entropy = request.specificEntropyJoulesPerKilogramKelvin;
    if (material) {
        if (!entropy || (material->temperatureKelvin && *material->temperatureKelvin > 0 &&
                         std::isfinite(*material->temperatureKelvin) &&
                         material->pressurePascals.value_or(request.pressurePascals) == request.pressurePascals)) {
            return std::move(*material);
        }
        material = std::unexpected(thermodynamics::ThermodynamicError{
            thermodynamics::ThermodynamicFailure::numericalFailure,
            "An isentropic material law must return a finite positive temperature in K at the trial pressure"});
    }
    auto reason = material.error().reason;
    if (entropy) {
        // The previous sweep's temperature cannot describe a failed inversion at a new pressure.
        reason = std::format("{} at q={:.17g}, {:.17g} J/(kg K), shell mass {:.17g} kg, local temperature unavailable",
                             reason, request.enclosedMassFraction, *entropy,
                             world::componentMassKilograms(request.components));
    }
    return std::unexpected(RadialError{RadialFailure::materialFailure, std::move(reason), shell.innerMassFraction,
                                       shell.outerMassFraction, request.pressurePascals,
                                       entropy ? std::numeric_limits<double>::quiet_NaN() : request.temperatureKelvin,
                                       iteration.solution.diagnostics, std::move(material.error())});
}

std::expected<void, RadialError> checkInteriorFaces(const RadialIteration& iteration,
                                                    std::span<const ShellTrial> trials) {
    for (std::size_t index = 0; index < trials.size(); ++index) {
        const auto& layer = *trials[index].layer;
        if (!layer.specificEntropyJoulesPerKilogramKelvin) {
            continue;
        }
        const auto& shell = iteration.solution.shells[index];
        auto request = shellRequest(shell, layer);
        // The innermost midpoint can be supported while the actual central pressure is not.
        request.enclosedMassFraction = shell.innerMassFraction;
        request.pressurePascals = shell.innerPressurePascals;
        if (auto result = evaluateShellMaterial(iteration, shell, request); !result) {
            return std::unexpected(std::move(result.error()));
        }
        // Check both compositions at a layer boundary. The free face carries no material.
        if (index + 1 < trials.size() && trials[index + 1].layer != &layer) {
            request.enclosedMassFraction = shell.outerMassFraction;
            request.pressurePascals = shell.outerPressurePascals;
            if (auto result = evaluateShellMaterial(iteration, shell, request); !result) {
                return std::unexpected(std::move(result.error()));
            }
        }
    }
    return {};
}
} // namespace derivean::simulation::hydrostatic
