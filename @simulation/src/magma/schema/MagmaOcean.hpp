#pragma once

#include "magma/schema/MagmaOceanCell.hpp"

#include <vector>

namespace derivean::simulation::magma {

// Initial inventory shared by every snapshot of this planet. Summaries are
// computed from the actual cells and use silicate mass as the weight.
struct MagmaOcean {
    std::vector<MagmaOceanCell> cells;
    chemistry::ElementMasses elements{};
    double silicateMassKilograms = 0.0;
    double enthalpyJoules = 0.0;
    double meanPotentialTemperatureKelvin = 0.0;
};

} // namespace derivean::simulation::magma
