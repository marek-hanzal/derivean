#pragma once

#include "magma/schema/MagmaOceanCell.hpp"
#include "magma/schema/MantleLayer.hpp"

#include <vector>

namespace derivean::simulation::magma {

// One confirmed or private candidate inventory. Summaries are
// computed from the actual cells and use silicate mass as the weight.
struct MagmaOcean {
    std::vector<MantleLayer> layers;   // Material owners, surface to core.
    std::vector<MagmaOceanCell> cells; // Column reductions for the map and MCP.
    double referencePotentialTemperatureKelvin = 0.0;
    double upperLayerDepthMeters = 0.0;
    chemistry::ElementMasses elements{};
    double silicateMassKilograms = 0.0;
    double enthalpyJoules = 0.0;
    double maximumNormalizedMixingRatePerSecond = 0.0;
    double meanPotentialTemperatureKelvin = 0.0;
};

} // namespace derivean::simulation::magma
