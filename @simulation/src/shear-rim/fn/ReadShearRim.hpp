#pragma once

#include "shear-fracture/schema/CoupledShearReading.hpp"
#include "shear-rim/schema/ShearRimReading.hpp"

namespace derivean::simulation::shearFracture {

// The selected contacts must describe the entire perimeter of one bank in grid topology.
[[nodiscard]] ShearRimReading readShearRim(const CoupledShearReading& shear) noexcept;

} // namespace derivean::simulation::shearFracture
