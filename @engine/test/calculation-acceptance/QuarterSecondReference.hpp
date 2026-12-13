#pragma once
#include <array>
#include <cstddef>

namespace derivean::engine::test {
// #467 uses 10 seconds. One fortieth is 1/4 s, hence 5 and 1 half-joules per tick.
// The independent recurrence has no graph, material bindings or interval conversions.
struct ReferenceBoundary {
    int sentHalfJoules = 0;
    int returnedHalfJoules = 0;
    int remainingReturnTicks = 0;

    constexpr double lowerJoules() const {
        return (2000 - sentHalfJoules + returnedHalfJoules) / 2.0;
    }

    constexpr double upperJoules() const {
        return (200 + sentHalfJoules - returnedHalfJoules) / 2.0;
    }
};

constexpr auto quarterSecondReference(bool shortened) {
    std::array<ReferenceBoundary, 41> boundaries{};
    for (std::size_t tick = 0; tick < 40; ++tick) {
        const auto previous = boundaries[tick];
        auto& next = boundaries[tick + 1];
        next = previous;
        if (previous.remainingReturnTicks > 0) {
            ++next.returnedHalfJoules;
            --next.remainingReturnTicks;
        }
        if (tick >= 12 && tick < (shortened ? 14U : 20U)) {
            next.sentHalfJoules += 5;
        }
        if (previous.sentHalfJoules < 20 && next.sentHalfJoules >= 20) {
            next.remainingReturnTicks = 12;
        }
    }
    return boundaries;
}

static_assert([] {
    constexpr auto full = quarterSecondReference(false);
    constexpr auto shortPulse = quarterSecondReference(true);
    return full[12].lowerJoules() == 1000 && full[16].lowerJoules() == 990 && full[16].remainingReturnTicks == 12 &&
           full[20].lowerJoules() == 982 && full[20].remainingReturnTicks == 8 && full[28].lowerJoules() == 986 &&
           full.back().upperJoules() == 114 && full.back().returnedHalfJoules == 12 &&
           shortPulse.back().upperJoules() == 105 && shortPulse.back().returnedHalfJoules == 0;
}());
} // namespace derivean::engine::test
