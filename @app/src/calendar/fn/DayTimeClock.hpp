#pragma once

#include "game/type/Command.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::app {

// Bounded physics/animation frame interval in @app (50 ms -> <= 6 Jolt 120 Hz substeps/frame).
inline constexpr double kMinPhysicsFrameSec = 0.001;
inline constexpr double kMaxPhysicsFrameSec = 0.05;

// Explicit 1x Day-Time wall-clock suspend/rebase threshold (matches engine MaxCalendarStepSeconds).
// Ordinary frame stalls (<= 10 s, e.g. 100 ms+ streaming/rendering hitches) preserve exact monotonic
// 1x wall-clock time without loss. Larger gaps (OS sleep, suspend, debugger pause) are treated as
// an implicit suspend and rebased cleanly (0 s calendar advance for the suspended gap).
inline constexpr double kDayTimeSuspendRebaseSec = derivean::MaxCalendarStepSeconds;

struct DayTimeClock {
    bool running{false};
    double anchorWallSec{0.0};
    double lastWallSec{0.0};
    double dispatchedSinceAnchorSec{0.0};
    uint64_t rebaseCount{0};
};

struct FrameTimeSlice {
    double physicsDt{1.0 / 60.0};   // bounded [kMinPhysicsFrameSec, kMaxPhysicsFrameSec] for physics/animation
    double calendarDt{0.0};         // exact 1x wall-clock delta (s) for Day-Time (0 when paused/rebased; closes out active slice on pause)
    bool rebased{false};            // true when clock started, resumed from pause, or rebased across a suspend gap
    bool closingActive{false};      // true on active -> paused/menu/globe transition when calendarDt closes out the preceding active interval
};

inline void resetDayTimeClock(DayTimeClock& clock) noexcept {
    clock = DayTimeClock{};
}

// Samples one frame's bounded physics delta and exact 1x Day-Time wall-clock delta.
// Pause/rebase policy:
//   1. Active -> paused/inactive (`clock.running && (!active || timeRate <= 0.001)`): closes out the
//      final elapsed active wall-clock slice up to `nowWallSec` (respecting `kDayTimeSuspendRebaseSec`)
//      with `closingActive = true`, then stops the clock so subsequent paused frames emit 0 s.
//   2. While already paused (`!clock.running && !shouldRun`), wall-clock time emits 0 s.
//   3. On initial start or resume after pause (`!clock.running && shouldRun`), the clock rebases to
//      `nowWallSec` (`calendarDt = 0`, `rebased = true`) so paused duration never leaks into Day-Time.
//   4. While continuously running, ordinary stalls (`wallGap <= kDayTimeSuspendRebaseSec`) emit the
//      exact monotonic delta relative to `anchorWallSec` (zero time loss, zero cumulative drift).
//   5. Non-monotonic timestamps or suspend gaps (`wallGap > kDayTimeSuspendRebaseSec`) rebase to
//      `nowWallSec` (`calendarDt = 0`, `rebased = true`).
[[nodiscard]] inline FrameTimeSlice sampleDayTimeClock(DayTimeClock& clock, double nowWallSec,
                                                       double rawFrameDtSec, bool active,
                                                       double timeRate) noexcept {
    FrameTimeSlice out{};
    const double safeRawDt = (std::isfinite(rawFrameDtSec) && rawFrameDtSec > 0.0) ? rawFrameDtSec : 0.0;
    out.physicsDt = std::clamp(safeRawDt, kMinPhysicsFrameSec, kMaxPhysicsFrameSec);

    const bool shouldRun = active && std::isfinite(timeRate) && timeRate > 0.001 && std::isfinite(nowWallSec);
    if (!shouldRun) {
        if (clock.running) {
            clock.running = false;
            const double wallGap = std::isfinite(nowWallSec) ? (nowWallSec - clock.lastWallSec) : -1.0;
            if (!std::isfinite(wallGap) || wallGap < 0.0 || wallGap > kDayTimeSuspendRebaseSec) {
                clock.dispatchedSinceAnchorSec = 0.0;
                ++clock.rebaseCount;
                out.calendarDt = 0.0;
                out.rebased = true;
                return out;
            }
            const double totalSinceAnchor = nowWallSec - clock.anchorWallSec;
            const double exactDelta = std::max(0.0, totalSinceAnchor - clock.dispatchedSinceAnchorSec);
            clock.lastWallSec = nowWallSec;
            clock.dispatchedSinceAnchorSec = 0.0;
            out.calendarDt = exactDelta;
            out.closingActive = exactDelta > 0.0;
            return out;
        }
        clock.dispatchedSinceAnchorSec = 0.0;
        out.calendarDt = 0.0;
        return out;
    }

    if (!clock.running) {
        clock.running = true;
        clock.anchorWallSec = nowWallSec;
        clock.lastWallSec = nowWallSec;
        clock.dispatchedSinceAnchorSec = 0.0;
        ++clock.rebaseCount;
        out.calendarDt = 0.0;
        out.rebased = true;
        return out;
    }

    const double wallGap = nowWallSec - clock.lastWallSec;
    if (!std::isfinite(wallGap) || wallGap < 0.0 || wallGap > kDayTimeSuspendRebaseSec) {
        clock.anchorWallSec = nowWallSec;
        clock.lastWallSec = nowWallSec;
        clock.dispatchedSinceAnchorSec = 0.0;
        ++clock.rebaseCount;
        out.calendarDt = 0.0;
        out.rebased = true;
        return out;
    }

    const double totalSinceAnchor = nowWallSec - clock.anchorWallSec;
    const double exactDelta = std::max(0.0, totalSinceAnchor - clock.dispatchedSinceAnchorSec);
    clock.lastWallSec = nowWallSec;
    clock.dispatchedSinceAnchorSec += exactDelta;
    out.calendarDt = exactDelta;
    return out;
}

} // namespace derivean::app
