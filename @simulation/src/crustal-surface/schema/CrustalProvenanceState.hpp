#pragma once

#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {

// First-class continuous-matter provenance state embedded in CrustalSurfaceState.
// Tracks exact extensive mass and centered time moments (relative to referenceEpochSeconds) so mean crustal
// age and age variance evolve without per-step full-grid age increments:
//   meanTime = referenceEpochSeconds + firstTimeMoment / extractionMass
//   variance = max(0, secondTimeMoment / extractionMass - (firstTimeMoment / extractionMass)^2)
// Also carries passive forward cohort tracers (SoA: cohortIndex * cellCount + cellIndex) and cumulative
// mantle exit ledgers with strictly zero feedback onto physical evolution.
struct CrustalProvenanceState {
    std::uint32_t cellCount = 0U;
    double referenceEpochSeconds = 0.0;
    double currentElapsedSeconds = 0.0;

    // Per-cell extensive crustal mass [kg] and centered first/second formation time moments.
    std::vector<double> extractionMassKilograms;
    std::vector<double> extractionFirstTimeMomentKilogramSeconds;
    std::vector<double> extractionSecondTimeMomentKilogramSecondsSquared;
    std::vector<double> crystallizationFirstTimeMomentKilogramSeconds;
    std::vector<double> crystallizationSecondTimeMomentKilogramSecondsSquared;
    std::vector<double> lastExposureTimeSeconds;

    // Dynamic forward cohort tracking: contiguous SoA layout [cohortIndex * cellCount + cellIndex].
    std::uint32_t cohortCount = 0U;
    std::vector<double> cohortMassesKilograms;

    // Per-cohort cumulative mass ledgers [kg] (each length == cohortCount).
    // True crustal exits (sum(inCrust) + subducted + delaminated + ablated == initialCohortMass):
    std::vector<double> subductedToMantleMassKilograms;
    std::vector<double> delaminatedToMantleMassKilograms;
    std::vector<double> ablatedMassKilograms;
    // In-crust petrologic conversion diagnostic (buoyant crust converted to dense eclogite/restite):
    std::vector<double> petrologyConvertedNonBuoyantMassKilograms;

    bool operator==(const CrustalProvenanceState&) const = default;
};

} // namespace derivean::simulation::crustalSurface
