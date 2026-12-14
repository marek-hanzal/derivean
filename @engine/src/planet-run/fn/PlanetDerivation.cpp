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
namespace {
using MaterialResult = std::expected<std::shared_ptr<const MaterialColumn::States>, std::string>;
using GravityResult = std::expected<std::shared_ptr<const simulation::gravity::GravityMechanics>, std::string>;

MaterialResult recover(const Snapshot& base, const world::MatterView& candidate, std::stop_token cancellation) {
    if (candidate == base.sample->matter) {
        return {};
    }
    const auto layers = refinedPlanetLayers(base, candidate);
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

GravityResult integrate(const Snapshot& base, const world::MatterView& candidate, std::stop_token cancellation) {
    if (candidate == base.sample->matter) {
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
    const double originalJoules = base.mechanics.potentialEnergyJoules;
    const double candidateJoules = mechanics->potentialEnergyJoules;
    const double allowedJoules = relativeEnergyAllowance * std::abs(originalJoules);
    if (!(std::abs(candidateJoules - originalJoules) <= allowedJoules)) {
        return std::unexpected(
            std::format("S05 binding energy changed from {} J to {} J after subdivision (limit {} J)", originalJoules,
                        candidateJoules, allowedJoules));
    }
    return std::make_shared<const simulation::gravity::GravityMechanics>(std::move(*mechanics));
}
} // namespace

simulation::refinement::RefinementInputs planetDerivation(const Snapshot& base, std::size_t pointLimit,
                                                          std::stop_token cancellation) {
    return {.requests = compositionRefinement(base.sample->matter, base.layerByPoint, pointLimit),
            .recoverMaterial =
                [&base, cancellation](const world::MatterView& candidate) {
                    return recover(base, candidate, cancellation);
                },
            .integrateGravity =
                [&base, cancellation](const world::MatterView& candidate) {
                    return integrate(base, candidate, cancellation);
                }};
}
} // namespace derivean::engine::planetRun
