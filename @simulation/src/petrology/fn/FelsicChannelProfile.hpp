#pragma once

namespace derivean::petrology {

struct FelsicChannelProfile {
    double mobilityKelvin{};
    double transportedKelvin{};
    double flowCentre{};
    double sweptShare{};
};

// Equal-conductance temperature for a no-slip half-channel on a linear geotherm
// from topKelvin to bottomKelvin (capped at PrimordialSolidusK), plus the depth
// centroid and swept fraction carried by the non-Newtonian flow (Jones & Maclennan 2005).
FelsicChannelProfile felsicChannelProfile(double topKelvin, double bottomKelvin);

} // namespace derivean::petrology
