#pragma once

namespace derivean::simulation::formation {

// Integration starts at the free surface and finishes at the body's metal mass coordinate.
struct MantleIntegral {
    double radiusMeters;
    double pressurePascals;
    double internalEnergyJoules; // M-ANEOS dunite reference, including compression.
};

} // namespace derivean::simulation::formation
