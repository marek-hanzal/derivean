#include "planet-run/fn/PlanetGraph.hpp"
#include "planet-run/fn/PlanetDerivation.hpp"

namespace derivean::engine::planetRun {
namespace {
std::expected<world::MatterView, std::string> derivationCandidate(const physical::SettlementOutput& settled) {
    if (!settled.value) {
        return std::unexpected(settled.value.error());
    }
    if (!*settled.value || !(*settled.value)->source || !(*settled.value)->replacements.empty()) {
        return std::unexpected("Planet derivation requires validated retained matter");
    }
    return (*settled.value)->source;
}

template <class Output, class Validity>
std::tuple<Output, Validity> derivedResult(std::expected<decltype(Output::value), std::string> result) {
    if (!result) {
        return {Output{}, Validity{{graph::CalculationAction::reject, {}, std::move(result.error())}}};
    }
    return {Output{std::move(*result)}, Validity{}};
}
} // namespace

std::tuple<PlanetMaterial, PlanetValidity<"planetMaterialValidity">> recoverPlanetMaterial(
    const physical::SettlementOutput& settled, const PlanetSourceInput& source, const PlanetLayerInput& layers,
    const PlanetCancellationInput& cancellation) {
    using Validity = PlanetValidity<"planetMaterialValidity">;
    const auto candidate = derivationCandidate(settled);
    if (!candidate) {
        return derivedResult<PlanetMaterial, Validity>(std::unexpected(candidate.error()));
    }
    if (!layers.value) {
        return derivedResult<PlanetMaterial, Validity>(
            std::unexpected("S08 layer mapping does not match the refinement source"));
    }
    return derivedResult<PlanetMaterial, Validity>(
        recoverRefinedMaterial(source.value, *layers.value, *candidate, cancellation.value));
}

std::tuple<PlanetGravity, PlanetValidity<"planetGravityValidity">> integratePlanetGravity(
    const physical::SettlementOutput& settled, const PlanetSourceInput& source,
    const PlanetBindingEnergyInput& bindingEnergy, const PlanetCancellationInput& cancellation) {
    using Validity = PlanetValidity<"planetGravityValidity">;
    const auto candidate = derivationCandidate(settled);
    if (!candidate) {
        return derivedResult<PlanetGravity, Validity>(std::unexpected(candidate.error()));
    }
    return derivedResult<PlanetGravity, Validity>(
        integrateRefinedGravity(source.value, bindingEnergy.value, *candidate, cancellation.value));
}
} // namespace derivean::engine::planetRun
