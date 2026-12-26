#pragma once

namespace derivean::application {

// Result of evaluating whether the desktop UI loop must redraw immediately or wait for the next
// throttled Deep-Time running progress interval.
struct DesktopFramePacingDecision {
    bool shouldRedraw = false;
    bool runningSnapshotDeferred = false;
    int deferredWaitMilliseconds = 16;
};

} // namespace derivean::application
