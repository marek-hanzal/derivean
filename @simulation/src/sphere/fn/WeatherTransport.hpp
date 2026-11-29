#pragma once

#include "sphere/type/SpectralAir.hpp"

namespace derivean::sim {

// Advances kg/m² of vapour through shared faces of the atmospheric grid.
std::vector<double> transportVapour(const SpectralAir& air, double seconds);

} // namespace derivean::sim
