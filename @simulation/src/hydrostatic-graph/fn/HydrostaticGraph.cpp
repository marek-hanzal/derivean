#include "hydrostatic-graph/fn/HydrostaticGraph.hpp"
#include <format>

namespace derivean::simulation::hydrostatic::binding {
namespace {
std::string describe(const RadialError& error) {
    const auto& residuals = error.diagnostics;
    auto reason =
        std::format("{} at q=[{:.17g}, {:.17g}], {:.17g} Pa, {:.17g} K after {} iterations, surface {:.17g} Pa, "
                    "relative mass {:.17g}, component {:.17g}, pressure {:.17g}, balance {:.17g}",
                    error.reason, error.innerMassFraction, error.outerMassFraction, error.pressurePascals,
                    error.temperatureKelvin, residuals.iterations, residuals.surfacePressurePascals,
                    residuals.relativeMassError, residuals.maximumRelativeComponentMassError,
                    residuals.maximumRelativePressureError, residuals.maximumRelativeBalanceError);
    if (error.materialError) {
        if (error.reason != error.materialError->reason) {
            reason += " " + error.materialError->reason;
        }
        for (const auto component : error.materialError->components) {
            reason += std::format(" component {}", component);
        }
    }
    return reason;
}
} // namespace

std::expected<Initial, std::string> initialize(RadialInput input) {
    auto first = initializeRadial(std::move(input));
    if (!first) {
        return std::unexpected(describe(first.error()));
    }
    return Initial{std::make_shared<const RadialIteration>(std::move(*first))};
}

std::tuple<Next, Convergence> iterate(const Previous& previous) {
    using Action = graph::CalculationAction;
    if (!previous.value) {
        return {Next{}, Convergence{{Action::reject, {}, "missing radial estimate"}}};
    }
    // A repeat may still have readers of the previous pass. Give the sweep its own candidate.
    auto next = std::make_shared<RadialIteration>(*previous.value);
    const auto converged = iterateRadial(*next);
    if (!converged) {
        return {Next{}, Convergence{{Action::reject, {}, describe(converged.error())}}};
    }
    return {Next{std::move(next)}, Convergence{{*converged ? Action::accept : Action::repeat}}};
}
} // namespace derivean::simulation::hydrostatic::binding
