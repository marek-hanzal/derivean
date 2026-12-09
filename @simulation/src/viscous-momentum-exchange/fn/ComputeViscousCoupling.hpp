#pragma once

#include "viscous-momentum-exchange/schema/ViscousMomentumFace.hpp"

namespace derivean::simulation::viscousMomentumExchange {

[[nodiscard]] constexpr double computeViscousCouplingKilogramsPerSecond(ViscousMomentumFace face) noexcept {
    return face.dynamicViscosityPascalSeconds * (face.areaSquareMeters / face.centroidSeparationMeters);
}

} // namespace derivean::simulation::viscousMomentumExchange
