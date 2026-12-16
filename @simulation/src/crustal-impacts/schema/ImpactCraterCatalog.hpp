#pragma once

#include "crustal-impacts/schema/ImpactCraterRecord.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Authoritative planetary impact crater state persisted losslessly across Deep-Time steps and PlanetArchive v15.
// Stores explicit regional/global macro basins (4 km .. 300 km) alongside per-cell solid-crust bombardment fluence,
// post-impact volcanic burial, and tectonic degradation driving mesoscale craters (40 m .. 4 km).
struct ImpactCraterCatalog {
    std::uint64_t bombardmentSeed = 0U;
    double elapsedBombardmentSeconds = 0.0;
    std::uint64_t completedStepCount = 0U;
    double referenceGravityMetersPerSecondSquared = 9.81;

    std::vector<ImpactCraterRecord> macroCraters;
    std::vector<float> cellImpactFluencePerSquareKilometer;
    std::vector<float> cellImpactBurialDepthMeters;
    std::vector<float> cellImpactBurialFluenceCeiling;
    std::vector<float> cellImpactDegradation;

    bool operator==(const ImpactCraterCatalog&) const = default;
};

} // namespace derivean::simulation::crustalImpacts
