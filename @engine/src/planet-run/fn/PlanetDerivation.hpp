#pragma once
#include "planet-run/schema/PlanetDerivation.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "refinement-execution/schema/RefinementLimits.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"

namespace derivean::engine::planetRun {
[[nodiscard]] refinement::RefinementLimits planetRefinementLimits(std::size_t initialPointCount);
[[nodiscard]] PlanetDerivation planetDerivation(const Snapshot& base, std::stop_token cancellation = {});
[[nodiscard]] simulation::refinement::RefinementInputs planetRefinementInputs(const PlanetDerivation& derivation,
                                                                              std::size_t pointLimit);
} // namespace derivean::engine::planetRun
