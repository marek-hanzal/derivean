#pragma once

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Compact 44-byte authoritative planetary macro impact crater record (D = 4 km .. 300 km).
// Conserves excavated bowl volume against raised rim and continuous r^-3 ejecta apron before burial or degradation.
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
    std::uint32_t hostCellIndex = 0U;

    bool operator==(const ImpactCraterRecord&) const = default;
};

} // namespace derivean::simulation::crustalImpacts
