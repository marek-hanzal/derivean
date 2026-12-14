#include "hydrostatic-graph/fn/HydrostaticGraph.hpp"
#include <format>

namespace derivean::simulation::hydrostatic::binding {
namespace {
std::string describe(const RadialError& error) {
    const auto& residuals = error.diagnostics;
    auto reason =
        std::format("{} at q=[{:.17g}, {:.17g}]", error.reason, error.innerMassFraction, error.outerMassFraction);
    if (error.pressurePascals > 0) {
        reason += std::format(", {:.17g} Pa", error.pressurePascals);
    }
    if (error.temperatureKelvin > 0) {
        reason += std::format(", {:.17g} K", error.temperatureKelvin);
    }
    if (residuals.iterations > 0) {
        reason += std::format(", iteration {}", residuals.iterations);
    }
    if (residuals.iterations || residuals.relativeMassError || residuals.maximumRelativeComponentMassError) {
        reason += std::format(", relative mass error {:.17g}, component error {:.17g}", residuals.relativeMassError,
                              residuals.maximumRelativeComponentMassError);
    }
    // A material failure can precede the very first pressure integration.
    if (error.failure == RadialFailure::iterationLimit || residuals.iterations > 1) {
        reason +=
            std::format(", last completed surface {:.17g} Pa, relative pressure error {:.17g}, balance error {:.17g}",
                        residuals.surfacePressurePascals, residuals.maximumRelativePressureError,
                        residuals.maximumRelativeBalanceError);
    }
    if (error.materialError) {
        if (!error.reason.starts_with(error.materialError->reason)) {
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
