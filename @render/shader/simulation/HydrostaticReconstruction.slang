#pragma once

// Elevation-shift-invariant Audusse et al. (2004, §2.1-2.2) hydrostatic depth reconstruction (Sterbenz 1974; #131).
// Evaluates the effective-bedrock step via pairwise differences (b_R - b_L) + (s_R - s_L) instead of
// (h_mobile + b) - max(b_L, b_R) so that elevated flat beds cancel to exact 0.0 and elevated slopes preserve full
// FP32 mobile-depth precision while guaranteeing 0 <= reconstructedDepth <= mobileDepth unconditionally.
void reconstructHydrostaticInterfaceDepths(
    float leftMobileDepth,
    float rightMobileDepth,
    float leftImmobilizedDepth,
    float rightImmobilizedDepth,
    float leftBedrockElevation,
    float rightBedrockElevation,
    out float leftReconstructedDepthOut,
    out float rightReconstructedDepthOut
) {
    // Keep the relative differences explicit on backends that otherwise reassociate under fast math.
    precise float bedrockRiseToRight = rightBedrockElevation - leftBedrockElevation;
    precise float immobilizedRiseToRight = rightImmobilizedDepth - leftImmobilizedDepth;
    precise float effectiveBedrockRiseToRight = bedrockRiseToRight + immobilizedRiseToRight;
    const float bedrockStepUpForLeft = max(0.0, effectiveBedrockRiseToRight);
    const float bedrockStepUpForRight = max(0.0, -effectiveBedrockRiseToRight);
    leftReconstructedDepthOut = min(leftMobileDepth, max(0.0, leftMobileDepth - bedrockStepUpForLeft));
    rightReconstructedDepthOut = min(rightMobileDepth, max(0.0, rightMobileDepth - bedrockStepUpForRight));
}
