#pragma once

#include "surface-flow/schema/SurfaceFlowLedger.hpp"

#include <vector>

namespace derivean::simulation::surfaceFlow {

// Per-edge paired volume flux and viscous heating returned alongside the conservation ledger so
// global planetary columns can apply bit-identical species-mass and internal-energy exchanges.
struct SurfaceFlowStepSummary {
    SurfaceFlowLedger ledger{};
    std::vector<double> edgeVolumeFluxesCubicMeters;
    std::vector<double> edgeViscousHeatingJoules;
};

} // namespace derivean::simulation::surfaceFlow
