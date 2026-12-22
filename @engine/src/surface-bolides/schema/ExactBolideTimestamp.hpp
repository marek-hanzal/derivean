#pragma once

#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"

#include <cstdint>

namespace derivean::engine::surfaceBolides {

using ExactBolideTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp;

[[nodiscard]] inline ExactBolideTimestamp normalizeBolideTimestamp(std::int64_t wholeSeconds,
                                                                   double fractionalSeconds) noexcept {
    return liveSurfaceTime::normalizeLiveSurfaceTimestamp(wholeSeconds, fractionalSeconds);
}

[[nodiscard]] inline ExactBolideTimestamp makeBolideTimestampFromExactSeconds(
    const simulation::time::ExactSeconds& exactSeconds, double additionalSeconds = 0.0) noexcept {
    return liveSurfaceTime::makeLiveSurfaceTimestampFromExactSeconds(exactSeconds, additionalSeconds);
}

[[nodiscard]] inline ExactBolideTimestamp advanceBolideTimestamp(const ExactBolideTimestamp& base,
                                                                 double deltaSeconds) noexcept {
    return liveSurfaceTime::advanceLiveSurfaceTimestamp(base, deltaSeconds);
}

[[nodiscard]] inline double bolideTimestampDifferenceSeconds(const ExactBolideTimestamp& later,
                                                             const ExactBolideTimestamp& earlier) noexcept {
    return liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(later, earlier);
}

} // namespace derivean::engine::surfaceBolides
