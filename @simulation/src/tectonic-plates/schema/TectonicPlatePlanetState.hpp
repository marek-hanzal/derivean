#pragma once

#include "tectonic-plates/schema/TectonicPlateCellState.hpp"
#include "tectonic-plates/schema/TectonicPlateEdgeState.hpp"
#include "tectonic-plates/schema/TectonicPlateRecord.hpp"

#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::simulation::tectonicPlates {

struct TectonicPlatePlanetState {
    std::vector<TectonicPlateCellState> cells;
    std::vector<TectonicPlateEdgeState> edges;
    std::vector<TectonicPlateRecord> plates;
    std::uint32_t nextPlateIdentifier = 1U;

    std::uint32_t activePlateCount = 0U;
    double rootMeanSquarePlateSpeedMetersPerSecond = 0.0;
    double maximumPlateSpeedMetersPerSecond = 0.0;
    double netLithosphereRotationRadiansPerSecond = 0.0;
    double divergentBoundaryLengthMeters = 0.0;
    double convergentBoundaryLengthMeters = 0.0;
    double transformBoundaryLengthMeters = 0.0;

    double meanLithosphereStressPascals = 0.0;
    double maximumLithosphereStressPascals = 0.0;
    double meanLithosphereDamage = 0.0;
    double rupturedEdgeFraction = 0.0;
    std::optional<double> plateTectonicsOnsetAgeYears = std::nullopt;
};

} // namespace derivean::simulation::tectonicPlates
