#pragma once

namespace derivean::sim {

struct ArcCornerFlow {
    double solidM3{};       // one-way mantle volume crossing the subarc section
    double coreDepthM{};   // measured down from the stationary wedge roof
    double thermalShare{}; // core temperature contrast relative to the arriving mantle
};

ArcCornerFlow arcCornerFlow(double apertureM, double sweptAreaM2, double activeLengthMYears);

} // namespace derivean::sim
