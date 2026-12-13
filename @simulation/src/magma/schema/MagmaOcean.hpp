#pragma once

#include "magma/schema/MagmaOceanCell.hpp"
#include "magma/schema/MantleLayer.hpp"

#include <vector>

namespace derivean::simulation::magma {

// Derived observations. Material stocks are owned by the world snapshot.
struct MagmaOcean {
    std::vector<MantleLayer> layers;   // Pressure and thermal readings, surface to core.
    std::vector<MagmaOceanCell> cells; // Column reductions for the map and MCP.
    double referencePotentialTemperatureKelvin = 0.0;
    double upperLayerDepthMeters = 0.0;
    chemistry::ElementMasses elements{};
    double silicateMassKilograms = 0.0;
    double internalEnergyJoules{};
    double potentialEnthalpyJoules{};
    // Non-spendable differences between the collision reference, local U and subsequent work.
    double assemblyReferenceChangeJoules{};
    double mechanicalChangeJoules{};
    double gasBoundaryWorkJoules{};
    bool evolved{};
    double meanPotentialTemperatureKelvin = 0.0;
};

} // namespace derivean::simulation::magma
