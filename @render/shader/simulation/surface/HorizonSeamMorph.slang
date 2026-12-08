#pragma once

static const float horizonSeamMorphStartMeters = 11500.0;
static const float horizonSeamMorphEndMeters = 16256.0;

float computeHorizonSeamMorphWeight(float distanceFromDomainCenterMeters) {
    const float fraction = clamp(
        (distanceFromDomainCenterMeters - horizonSeamMorphStartMeters) /
        (horizonSeamMorphEndMeters - horizonSeamMorphStartMeters), 0.0, 1.0
    );
    return fraction * fraction * (3.0 - 2.0 * fraction);
}
