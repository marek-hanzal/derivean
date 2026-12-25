#pragma once

#include "column-erosion/schema/ColumnErosionStepSummary.hpp"
#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnErosion {

struct FluvialTransportStepResult {
    double transportedCrustMassKilograms = 0.0;
    double maximumIncisionDepthMeters = 0.0;
    std::uint32_t activeColumnCount = 0U;
    bool ranFluvialSweep = false;
};

// Operator 1: Strictly mass- and energy-conserving Whipple-Tucker (1999) stream-power incision with Yuan et al. (2019)
// implicit slope-preserving depth limiting and Davy-Lague (2009) top-to-bottom conservative sediment routing and
// coastal shelf delta deposition. Guarantees exact 1T == NT bitwise parity.
[[nodiscard]] FluvialTransportStepResult evaluateFluvialStreamPowerTransport(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    const columnHydrosphere::HydrosphereErosionClimateContext& climateContext, double durationSeconds,
    std::size_t cellChunkSize, ColumnErosionWorkspace& workspace, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnErosion
