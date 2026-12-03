#include "sphere/fn/ChannelProfile.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::sim {
namespace {

bool validFraction(double fraction) { return fraction > 0.0 && fraction <= ChannelMaxBankShare; }

bool onFace(const std::array<double, 3>& bary) {
    return std::all_of(bary.begin(), bary.end(), [](double w) { return 0.0 <= w && w <= 1.0; });
}

double rimDepth(double fraction, double incisionDepthM, double uncutRiseM) {
    if (!validFraction(fraction) || !(incisionDepthM > 0.0) ||
        !std::isfinite(incisionDepthM) || !std::isfinite(uncutRiseM)) return 0.0;
    return std::fma(fraction, uncutRiseM, incisionDepthM);
}

} // namespace

double channelCutShare(double fraction) {
    if (!validFraction(fraction)) return 0.0;
    return fraction * (1.0 - (2.0 * ChannelEndRampShare + fraction) / 3.0);
}

ChannelProfileSample sampleChannelProfile(std::array<double, 3> bary, double fraction) {
    if (!validFraction(fraction) || !onFace(bary)) return {};

    const auto [a, b, c] = bary;
    if (c < fraction) {
        const std::array limits{a / ChannelEndRampShare, b / ChannelEndRampShare, 1.0 - c / fraction};
        const auto limit = std::min_element(limits.begin(), limits.end());
        const std::size_t active = std::size_t(limit - limits.begin());
        ChannelProfileSample result{-std::max(0.0, *limit), {}};
        // Use the interior derivative on the edges of the half-face, even
        // where the taper has reached zero.
        result.gradient[active] = active == 2 ? 1.0 / fraction : -1.0 / ChannelEndRampShare;
        return result;
    }

    // The cubic a*b*(c-f) on the outer triangle integrates to (1-f)^5/60 of
    // the face area; normalizing by channelCutShare(f) gives zero net volume
    // and peak shoulder amplitude channelCutShare(f) / (0.45 * (1-f)^2).
    const double outside = 1.0 - fraction;
    const double square = outside * outside;
    const double scale = 60.0 * channelCutShare(fraction) / (square * square * outside);
    const double offset = c - fraction;
    return {scale * a * b * offset, {scale * b * offset, scale * a * offset, scale * a * b}};
}

ChannelWaterSection channelWaterSection(double area, double fraction, double incisionDepthM, double uncutRiseM) {
    const double rim = rimDepth(fraction, incisionDepthM, uncutRiseM);
    if (!(area > 0.0 && rim > 0.0) || !std::isfinite(area) || !std::isfinite(rim)) return {};

    const double areaOverGrade = area * (fraction / rim);
    const double quadratic = (1.0 - 2.0 * ChannelEndRampShare) * areaOverGrade;
    // Algebraically this is A/3*(4*taper/(D*m) - (1+2*taper*B/D)/m²),
    // where m = rim/fraction. Both terms here are positive in the domain.
    const double cubic = (areaOverGrade / 3.0) *
        (2.0 * ChannelEndRampShare / incisionDepthM + (2.0 * ChannelEndRampShare - fraction) / rim);
    if (!std::isfinite(quadratic) || !std::isfinite(cubic)) return {};
    return {quadratic, cubic};
}

double sampleChannelWaterDepth(std::array<double, 3> bary, double fraction, double incisionDepthM,
                               double uncutRiseM, double stageDepthM) {
    if (!(stageDepthM > 0.0 && bary[2] < fraction) || !onFace(bary)) return 0.0;
    const double rim = rimDepth(fraction, incisionDepthM, uncutRiseM);
    if (!(rim > 0.0) || !std::isfinite(rim)) return 0.0;

    const auto [a, b, c] = bary;
    const double stage = std::min({stageDepthM, incisionDepthM, rim});
    const double across = std::fma(-rim, c / fraction, stage);
    const double endTaper = 1.0 - std::min(a, b) / ChannelEndRampShare;
    const double along = std::fma(-incisionDepthM, endTaper, std::fma(-uncutRiseM, c, stage));
    return std::max(0.0, std::min(across, along));
}

} // namespace derivean::sim
