#pragma once

#include "planet-poi/schema/PlanetPointOfInterest.hpp"

#include <cstdint>
#include <span>

namespace derivean::engine::planetPointOfInterest {

struct LandmarkNamingMetadata {
    bool isRiftBasin = false;
    bool isActiveVolcanicVent = false;
    bool isPolarExtreme = false;
    bool isThermalAnomaly = false;
    bool isHighestSummit = false;
};

void assignDeterministicLandmarkNames(std::span<PlanetPointOfInterest> pointsOfInterest,
                                      std::span<const LandmarkNamingMetadata> metadata, std::uint64_t planetSeed);

} // namespace derivean::engine::planetPointOfInterest
