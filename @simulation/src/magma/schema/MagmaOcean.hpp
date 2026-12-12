#pragma once

#include "magma/schema/MagmaOceanCell.hpp"
#include "magma/schema/MantleLayer.hpp"

#include <vector>

namespace derivean::simulation::magma {

// Initial inventory shared by every snapshot of this planet. Summaries are
// computed from the actual cells and use silicate mass as the weight.
struct MagmaOcean {
    std::vector<MantleLayer> layers;   // Material owners, surface to core.
    std::vector<MagmaOceanCell> cells; // Column reductions for the map and MCP.
    double upperLayerDepthMeters = 0.0;
    chemistry::ElementMasses elements{};
    double silicateMassKilograms = 0.0;
    double enthalpyJoules = 0.0;
    double meanPotentialTemperatureKelvin = 0.0;
};

} // namespace derivean::simulation::magma
