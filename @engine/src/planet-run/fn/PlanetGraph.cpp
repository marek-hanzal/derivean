#include "planet-run/fn/PlanetGraph.hpp"

namespace derivean::engine::planetRun {
namespace {
template <class Output, class Validity>
std::tuple<Output, Validity> derive(const physical::SettlementOutput& settled, const auto& calculate) {
    if (!settled.value) {
        return {Output{}, Validity{{graph::CalculationAction::reject, {}, settled.value.error()}}};
    }
    const auto& settlement = **settled.value;
    if (!calculate || !settlement.source || !settlement.replacements.empty()) {
        return {
            Output{},
            Validity{{graph::CalculationAction::reject, {}, "Planet derivation requires validated retained matter"}}};
    }
    auto output = calculate(settlement.source);
    if (!output) {
        return {Output{}, Validity{{graph::CalculationAction::reject, {}, std::move(output.error())}}};
    }
    return {Output{std::move(*output)}, Validity{}};
}
} // namespace

std::tuple<PlanetMaterial, PlanetValidity<"planetMaterialValidity">> recoverPlanetMaterial(
    const physical::SettlementOutput& settled, const physical::ParametersInput& parameters) {
    return derive<PlanetMaterial, PlanetValidity<"planetMaterialValidity">>(settled,
                                                                            parameters.value->laws->recoverMaterial);
}

std::tuple<PlanetGravity, PlanetValidity<"planetGravityValidity">> integratePlanetGravity(
    const physical::SettlementOutput& settled, const physical::ParametersInput& parameters) {
    return derive<PlanetGravity, PlanetValidity<"planetGravityValidity">>(settled,
                                                                          parameters.value->laws->integrateGravity);
}
} // namespace derivean::engine::planetRun
