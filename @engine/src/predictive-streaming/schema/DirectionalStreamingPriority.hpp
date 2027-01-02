#pragma once

namespace derivean::engine::predictiveStreaming {

// Result of evaluating a candidate tile, brick, or page against an asymmetric predictive streaming focus.
// Higher priorityScore means load/bake sooner; higher evictionUrgencyScore means evict sooner.
struct DirectionalStreamingPriority {
    double radialDistanceMeters = 0.0;
    double longitudinalOffsetMeters = 0.0;
    double normalizedEllipsoidDistance = 0.0;
    double priorityScore = 0.0;
    double evictionUrgencyScore = 0.0;
    bool insideSafetyBubble = false;
    bool insidePredictiveEllipsoid = false;
};

} // namespace derivean::engine::predictiveStreaming
