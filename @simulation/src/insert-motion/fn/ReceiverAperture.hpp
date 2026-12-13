#pragma once
#include "insert-motion/schema/InsertBody.hpp"
#include "world-layout/schema/FacePulse.hpp"
#include <optional>

namespace derivean::simulation::magma::inserts {

// The first and second apertures are extruded along the incident normal.
bool receiverAperture(const InsertBody& body, const world::FacePulse& pulse, std::optional<world::FacePulse>& first,
                      std::optional<world::FacePulse>& second);
bool supportedPath(const InsertBody& body, const world::FacePulse& pulse);

} // namespace derivean::simulation::magma::inserts
