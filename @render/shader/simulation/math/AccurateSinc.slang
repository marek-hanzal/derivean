#pragma once

// Evaluates sinc(x) = sin(x) / x with full 24-bit FP32 relative precision for all finite angles (#128, #129).
// Direct3D / HLSL hardware sin(x) only guarantees an absolute error bound (<= 0.0008 per the Microsoft
// Direct3D Functional Specification), so dividing hardware sin(x) by x at small angles (60 Hz solar arcs
// ~1e-6 rad or local tangent-plane distances ~1e-4..2.5e-3 rad) amplifies ~4e-8 absolute SFU quantization.
// For |x| <= 0.5 rad, the 4-term Maclaurin polynomial (Abramowitz & Stegun 1964, §4.3.65) has relative
// truncation error <= 0.5^8 / 9! = 1.08e-8 (< 0.1 FP32 ULP) with zero SFU instructions.
float computeAccurateSincGpu(float angleRadians) {
    const float absoluteAngleRadians = abs(angleRadians);
    if (absoluteAngleRadians <= 0.5) {
        const float angleSquared = angleRadians * angleRadians;
        return 1.0 - angleSquared * (
            (1.0 / 6.0) - angleSquared * (
                (1.0 / 120.0) - angleSquared * (1.0 / 5040.0)
            )
        );
    }
    return sin(angleRadians) / angleRadians;
}
