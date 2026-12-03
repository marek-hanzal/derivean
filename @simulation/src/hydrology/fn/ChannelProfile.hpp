#pragma once

#include <array>

namespace derivean::hydrology {

inline constexpr double ChannelEndRampShare = 0.25;
inline constexpr double ChannelMaxBankShare = 0.25;

struct ChannelProfileSample {
    double value{};
    std::array<double, 3> gradient{};
};

struct ChannelWaterSection {
    double quadratic{}, cubic{};
};

// Fraction is half the channel width divided by this bank's run, in (0, 0.25].
// The third barycentric coordinate is opposite the edge carrying the channel.
ChannelProfileSample sampleChannelProfile(std::array<double, 3> bary, double fraction);
double channelCutShare(double fraction); // Integral of the unit cut divided by the half-face area.

// The submerged volume at a stage h above the cut axis is quadratic*h² + cubic*h³.
// The coefficients apply through the lower of the end and side rims.
ChannelWaterSection channelWaterSection(double area, double fraction, double incisionDepthM, double uncutRiseM);
double sampleChannelWaterDepth(std::array<double, 3> bary, double fraction, double incisionDepthM,
                               double uncutRiseM, double stageDepthM);

} // namespace derivean::hydrology
