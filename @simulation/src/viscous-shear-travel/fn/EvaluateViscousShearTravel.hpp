#pragma once

#include "viscous-momentum-exchange/schema/ViscousMomentumFace.hpp"
#include "viscous-shear-travel/schema/ViscousShearTravel.hpp"

#include <optional>

namespace derivean::simulation::viscousShearTravel {

// Both displacements are measured from the instant at which the initial momenta were assigned.
[[nodiscard]] std::optional<ViscousShearTravel> evaluateViscousShearTravel(
    viscousMomentumExchange::ViscousMomentumFace face, viscousMomentumExchange::ViscousMomentumState initial,
    double elapsedSeconds) noexcept;

} // namespace derivean::simulation::viscousShearTravel
