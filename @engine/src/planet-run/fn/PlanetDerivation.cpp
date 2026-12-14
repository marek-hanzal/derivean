#include "planet-run/fn/PlanetDerivation.hpp"
#include "gravity/fn/Gravity.hpp"
#include "initial-mixing-material/fn/Material.hpp"
#include "planet-run/fn/CompositionRefinement.hpp"
#include "planet-run/fn/RefinedPlanetLayers.hpp"
#include "planet-run/schema/PlanetQueue.hpp"
#include "seeded-planet/fn/RecoverMaterial.hpp"
#include <cmath>
#include <format>
#include <limits>

namespace derivean::engine::planetRun {
std::expected<std::shared_ptr<const MaterialColumn::States>, std::string> recoverRefinedMaterial(
    const world::MatterView& source, std::span<const std::size_t> sourceLayers, const world::MatterView& candidate,
    std::stop_token cancellation) {
    if (candidate == source) {
        return {};
    }
    const auto layers = refinedPlanetLayers(source, sourceLayers, candidate);
    if (!layers) {
        return std::unexpected(layers.error());
    }
    // S03 already schedules S04 alongside S05. Run each S04 point in this worker's own batch.
    WorkQueue localWorker;
    PlanetQueue workers{localWorker, cancellation};
    auto material = seededPlanet::recoverMaterial(*candidate->fields, *layers, workers);
    if (!material) {
        return std::unexpected(std::move(material.error()));
    }
    if (auto validated = simulation::initialMixing::inventories(*candidate->fields, *material); !validated) {
        return std::unexpected(std::move(validated.error()));
    }
    return std::make_shared<const MaterialColumn::States>(std::move(*material));
}

std::expected<std::shared_ptr<const simulation::gravity::GravityMechanics>, std::string> integrateRefinedGravity(
    const world::MatterView& source, double originalJoules, const world::MatterView& candidate,
    std::stop_token cancellation) {
    if (!std::isfinite(originalJoules) || originalJoules >= 0) {
        return std::unexpected("invalid gravitational potential energy in joules");
    }
    if (candidate == source) {
        return {};
    }
    const auto field = simulation::gravity::assembleGravityField(candidate->fields);
    if (!field) {
        return std::unexpected(field.error());
    }
    auto mechanics = simulation::gravity::gravityMechanicsWithDiagnostics(*field, cancellation);
    if (!mechanics) {
        return std::unexpected(std::move(mechanics.error().reason));
    }

    // A partition preserves the binding field. Allow two S05 integration tolerances plus the
    // S09e restriction tolerance and reduction rounding (docs/planet-adaptation.md).
    constexpr double relativeEnergyAllowance = 2e-4 + 1e-10 + 1024 * std::numeric_limits<double>::epsilon();
    const double candidateJoules = mechanics->potentialEnergyJoules;
    const double allowedJoules = relativeEnergyAllowance * std::abs(originalJoules);
    if (!(std::abs(candidateJoules - originalJoules) <= allowedJoules)) {
        return std::unexpected(
            std::format("S05 binding energy changed from {} J to {} J after subdivision (limit {} J)", originalJoules,
                        candidateJoules, allowedJoules));
    }
    return std::make_shared<const simulation::gravity::GravityMechanics>(std::move(*mechanics));
}

PlanetDerivation planetDerivation(const Snapshot& base, std::stop_token cancellation) {
    return {base.sample->matter, std::make_shared<const std::vector<std::size_t>>(base.layerByPoint),
            base.mechanics.potentialEnergyJoules, cancellation};
}

simulation::refinement::RefinementInputs planetRefinementInputs(const PlanetDerivation& derivation,
                                                                std::size_t pointLimit) {
    return {.requests = compositionRefinement(derivation.source, derivation.layerByPoint, pointLimit)};
}
} // namespace derivean::engine::planetRun
