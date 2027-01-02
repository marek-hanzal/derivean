#pragma once

#include "predictive-streaming/constant/PredictiveStreamingConstants.hpp"

namespace derivean::engine::predictiveStreaming {

// Configuration for the asymmetric velocity- and view-predictive streaming ellipsoid.
// When stationaryViewBiasFraction == 0.0, zero velocity reduces strictly to a symmetric circle/sphere centered on the
// observer for 100% backward-consistent stationary streaming.
struct PredictiveStreamingParameters {
    double baseRadiusMeters = 100.0;
    double safetyBubbleRadiusMeters = 25.0;
    double lookaheadSeconds = 1.5;
    double maximumLeadOffsetMeters = 35.0;
    double stationarySpeedThresholdMetersPerSecond = predictiveStreamingDefaultStationarySpeedMetersPerSecond;
    double cruiseSpeedReferenceMetersPerSecond = predictiveStreamingDefaultCruiseSpeedMetersPerSecond;
    double forwardElongationMultiplier = predictiveStreamingDefaultForwardElongationMultiplier;
    double trailingShrinkMultiplier = predictiveStreamingDefaultTrailingShrinkMultiplier;
    double lateralScaleMultiplier = predictiveStreamingDefaultLateralScaleMultiplier;
    double viewDirectionBlendWeight = predictiveStreamingDefaultViewDirectionBlendWeight;
    double stationaryViewBiasFraction = 0.0;
};

} // namespace derivean::engine::predictiveStreaming
