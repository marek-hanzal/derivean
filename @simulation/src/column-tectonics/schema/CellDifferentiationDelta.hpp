#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Per-cell Pass 1 differentiation mass/energy deltas and process flags accumulated before sparse commit.
struct CellDifferentiationDelta {
    double basaltMassDeltaKilograms = 0.0;
    double felsicMassDeltaKilograms = 0.0;
    double mantleMassDeltaKilograms = 0.0;
    double crustEnergyDeltaJoules = 0.0;
    double mantleEnergyDeltaJoules = 0.0;
    double ridgeEmplacedMassKilograms = 0.0;
    double decompressionEmplacedMassKilograms = 0.0;
    double basaltRecycledMassKilograms = 0.0;
    double edgeSubductedBasaltMassKilograms = 0.0;
    double delaminatedLithosphereMeters = 0.0;
    double effectiveRecyclingThresholdMeters = 0.0;
    double eclogiteMaturityFraction = 0.0;
    double solidFraction = 0.0;
    double arcFelsicMassKilograms = 0.0;
    double localArcFelsicMassKilograms = 0.0;
    double slabLoadKilogramsPerSquareMeter = 0.0;
    std::uint8_t activityMask = 0U;
    bool needsBasaltSubduction = false;
    bool needsEclogiteDelamination = false;
    bool hasSubductionOrDelamination = false;
    bool hasOverridingArc = false;
};

} // namespace derivean::simulation::columnTectonics
