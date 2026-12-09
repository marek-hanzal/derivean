#pragma once

#include "brittle-bond/schema/BrittleBondResponse.hpp"

#include <optional>

namespace derivean::simulation::brittleBond {

// One preloaded elastic link at the instant of release, with tension positive.
[[nodiscard]] std::optional<BrittleBondResponse> evaluateBrittleBond(
    double normalStressPascals, double youngModulusPascals, double gaugeLengthMeters,
    double contactAreaSquareMeters, double singleFaceEnergyJoulesPerSquareMeter) noexcept;

} // namespace derivean::simulation::brittleBond
