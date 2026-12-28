#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Summary of secular Rayleigh-Taylor dense metallic-iron diapiric foundering into PlanetCoreReservoir.
struct MetallicDiapirSegregationSummary {
    double segregatedCoreIronMassKilograms = 0.0;
    double segregatedCoreIronEnergyJoules = 0.0;
    std::uint32_t activeSegregatingColumnCount = 0U;
};

} // namespace derivean::simulation::columnTectonics
