#pragma once

namespace derivean::petrology {

struct ArcCornerFlow {
    double solidM3{};       // one-way mantle volume crossing the subarc section
    double coreDepthM{};   // measured down from the stationary wedge roof
    double thermalShare{}; // core temperature contrast relative to the arriving mantle
};

// Analytic mantle-wedge corner flow (McKenzie 1969; England & Wilkins 2004, credits/planet.md).
// When dipRad > 0, evaluates corner flow at the dynamic slab dip (bounded to [SlabMinDipRad,
// SlabMaxDipRad]) and dip-dependent arc path H_arc / sin(dip); otherwise uses the Syracuse &
// Abers (2006) baseline circular-arc terminal tangent (~47.45 deg).
ArcCornerFlow arcCornerFlow(double apertureM, double sweptAreaM2, double activeLengthMYears,
                            double dipRad = -1.0);

} // namespace derivean::petrology
