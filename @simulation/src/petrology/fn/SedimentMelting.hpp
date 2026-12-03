#pragma once

namespace derivean::petrology {

inline constexpr double WetPeliteMaximumPressurePa = 3.5e9; // Hermann & Spandler (2008), credits/planet.md

struct SedimentMelt {
    double volumeM3{}; // dry felsic rock equivalent
    double waterM3{};  // liquid-water equivalent
    double kelvin{};   // temperature after the sediment pays the latent heat
};

SedimentMelt sedimentMelt(double pressurePa, double kelvin, double felsicM3, double waterM3,
                          double previouslyExtractedM3 = 0.0);

} // namespace derivean::petrology
