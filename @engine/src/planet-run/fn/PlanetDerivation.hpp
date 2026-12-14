#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include "planet-run/schema/PlanetDerivation.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::planetRun {
[[nodiscard]] PlanetDerivation planetDerivation(const Snapshot& base, std::stop_token cancellation = {});
[[nodiscard]] simulation::refinement::RefinementInputs planetRefinementInputs(const PlanetDerivation& derivation,
                                                                              std::size_t pointLimit);
[[nodiscard]] std::expected<std::shared_ptr<const MaterialColumn::States>, std::string> recoverRefinedMaterial(
    const world::MatterView& source, std::span<const std::size_t> sourceLayers, const world::MatterView& candidate,
    std::stop_token cancellation);
[[nodiscard]] std::expected<std::shared_ptr<const simulation::gravity::GravityMechanics>, std::string>
integrateRefinedGravity(const world::MatterView& source, double originalJoules, const world::MatterView& candidate,
                        std::stop_token cancellation);
} // namespace derivean::engine::planetRun
