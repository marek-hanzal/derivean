#pragma once

#include "crack-neighbor-opening/schema/CrackNeighborOpening.hpp"

#include <optional>

namespace derivean::simulation::crackNeighborOpening {

[[nodiscard]] std::optional<CrackNeighborOpening> assessCrackNeighborOpening(double availableBeforeJoules,
    double availableAfterJoules, double ligamentAreaSquareMeters, double singleFaceEnergyJoulesPerSquareMeter,
    bool canInitiateBefore, bool canInitiateAfter) noexcept;

} // namespace derivean::simulation::crackNeighborOpening
