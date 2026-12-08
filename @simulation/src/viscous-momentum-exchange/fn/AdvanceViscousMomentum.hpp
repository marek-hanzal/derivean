#pragma once

#include "viscous-momentum-exchange/schema/ViscousMomentumFace.hpp"
#include "viscous-momentum-exchange/schema/ViscousMomentumState.hpp"

#include <optional>

namespace derivean::simulation::viscousMomentumExchange {

// The relative speed decays by one factor of e over this time. Zero viscosity gives an infinite time.
[[nodiscard]] std::optional<double> computeViscousMomentumRelaxationSeconds(ViscousMomentumFace face) noexcept;

// Integrate the tangential traction across one face of a closed pair with fixed masses and geometry.
[[nodiscard]] std::optional<ViscousMomentumState> advanceViscousMomentum(
    ViscousMomentumFace face, ViscousMomentumState state, double stepSeconds) noexcept;

} // namespace derivean::simulation::viscousMomentumExchange
