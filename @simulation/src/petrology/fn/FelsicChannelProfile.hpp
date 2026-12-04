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

// Exact parabolic conductive-plus-radiogenic geotherm overload passing the channel
// midpoint temperature midKelvin (falls back to the fast linear table when curvature < 0.5 K).
FelsicChannelProfile felsicChannelProfile(double topKelvin, double bottomKelvin, double midKelvin);

} // namespace derivean::petrology
