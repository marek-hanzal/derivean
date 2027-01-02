#pragma once

#include <array>
#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Controls optional multi-substep batching of 16-layer stratigraphy advection across bulk CFL substeps while keeping
// exact donor-bounded mass and constituent conservation (< 1e-15).
struct StratigraphyBatchControl {
    bool useBatchedStratigraphy = false;
    bool isBatchStartSubstep = false;
    bool isBatchFlushSubstep = true;
};

// Per-column batch-start stratigraphy baseline and accumulated antisymmetric lateral, offscraping, basal-spreading,
// and subduction transfers flushed once per stratigraphy batch in exact deterministic neighbor-slot order.
struct CellStratigraphyBatchState {
    double batchStartBasaltMassKilograms = 0.0;
    double batchStartFelsicMassKilograms = 0.0;
    double batchStartSurfaceIronMassKilograms = 0.0;
    double batchStartAvailableBasalFelsicMassKilograms = -1.0;
    std::uint8_t batchStartStratigraphyConstituentMask = 0U;

    double accumulatedOutgoingBasaltAdvectKilograms = 0.0;
    double accumulatedOutgoingFelsicAdvectKilograms = 0.0;
    double accumulatedOutgoingIronAdvectKilograms = 0.0;
    double accumulatedOutgoingSilicateAdvectKilograms = 0.0;
    double accumulatedOutgoingOffscrapedFelsicKilograms = 0.0;
    double accumulatedOutgoingSpreadFelsicKilograms = 0.0;
    double accumulatedIncomingSpreadFelsicKilograms = 0.0;
    double accumulatedSubductedBasaltKilograms = 0.0;
    double accumulatedSubductedVeneerFelsicKilograms = 0.0;
    double accumulatedSubductedSurfaceIronKilograms = 0.0;

    std::array<double, 6U> accumulatedIncomingBasaltKilograms{};
    std::array<double, 6U> accumulatedIncomingFelsicKilograms{};
    std::array<double, 6U> accumulatedIncomingIronKilograms{};
    std::array<double, 6U> accumulatedIncomingOffscrapedFelsicKilograms{};
};

} // namespace derivean::simulation::columnTectonics
