#pragma once

#include "weather/type/SpectralAir.hpp"

namespace derivean::weather {

// Advances kg/m² of vapour through shared faces of the atmospheric grid.
void transportVapourInto(const SpectralAir& air, double seconds, std::vector<double>& outWater);
std::vector<double> transportVapour(const SpectralAir& air, double seconds);

} // namespace derivean::weather
