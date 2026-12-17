#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "crustal-tectonics/schema/TectonicsLedger.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <vector>

namespace derivean::simulation::crustalTectonics {

struct CrustalTectonicsResult {
    world::MaterialFields fields;
    std::vector<thermodynamics::ThermodynamicState> states;
    TectonicSurfaceState surfaceState;
    PlanetaryMorphologyMemory morphologyMemory;
    crustalSurface::CrustalSurfaceState crustalSurface;
    TectonicsLedger ledger{};
    // Non-archived crustal-surface process diagnostics (TectonicsLedger remains binary-archive invariant).
    double subductedCrustMassKilograms = 0.0;
    double subductionMantleRecycledMassKilograms = 0.0;
    double arcEmplacedCrustMassKilograms = 0.0;
    double recycledRootMassRequestedKilograms = 0.0;
    double recycledRootMassReturnedKilograms = 0.0;
    double recycledRootMassResidualKilograms = 0.0;
    double channelFlowTransportedVolumeCubicMeters = 0.0;
    std::uint32_t channelFlowUnconvergedSubstepCount = 0U;
    std::uint32_t plateSolverNonPositivePreconditionerEventCount = 0U;
    std::uint32_t activeSubductionTrenchCellCount = 0U;
    std::uint32_t activeVolcanicArcCellCount = 0U;
    double arcFluxFiftyPercentAreaFraction = 0.0;
    double arcFluxNinetyPercentAreaFraction = 0.0;
};

} // namespace derivean::simulation::crustalTectonics
