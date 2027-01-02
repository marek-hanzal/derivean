#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Two-level Osher & Sanders (1983) / Berger & Oliger (1984) conservative active-set local time-stepping schedule for
// crustal advection and lower-crustal spreading: coarse-interior edges advance once at coarseDurationSeconds on
// substep 0 while active edges and fine+halo cells advance at fineSubstepDurationSeconds across all substeps.
struct CrustalAdvectionLocalTimeStepSchedule {
    bool useActiveSetLocalTimeStepping = false;
    double coarseDurationSeconds = 0.0;
    double fineSubstepDurationSeconds = 0.0;
    double inverseSubstepCount = 1.0;
    std::uint32_t activeAndHaloCellCount = 0U;
    std::uint32_t activeEdgeCount = 0U;
};

} // namespace derivean::simulation::columnTectonics
