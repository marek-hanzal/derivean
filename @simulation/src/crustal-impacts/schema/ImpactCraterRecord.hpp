#pragma once

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Authoritative planetary macro impact crater record (D = 4 km .. 300 km).
// Conserves excavated bowl volume against raised rim and continuous r^-3 ejecta apron before burial or degradation,
// including oblique impact angle (< 15 deg grazing ellipticity), geographic downrange azimuth, and causal history IDs.
struct ImpactCraterRecord {
    float centerDirectionX = 0.0F;
    float centerDirectionY = 1.0F;
    float centerDirectionZ = 0.0F;
    float rimRadiusMeters = 0.0F;
    float excavationDepthMeters = 0.0F;
    float rimHeightMeters = 0.0F;
    float centralUpliftHeightMeters = 0.0F;
    float burialFillMeters = 0.0F;
    float degradationFraction = 0.0F;
    float complexityBlend = 0.0F;
    float impactAngleRadians = 0.78539819F;
    float impactAzimuthRadians = 0.0F;
    std::uint32_t hostCellIndex = 0U;
    std::uint64_t morphologySeed = 0U;
    std::uint64_t historyEventIdentifier = 0U;
    std::uint64_t causeEventIdentifier = 0U;

    bool operator==(const ImpactCraterRecord&) const = default;
};

} // namespace derivean::simulation::crustalImpacts
