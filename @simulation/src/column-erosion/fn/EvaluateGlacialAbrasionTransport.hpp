#pragma once

#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnErosion {

struct GlacialTransportStepResult {
    double transportedCrustMassKilograms = 0.0;
    double maximumOverdeepeningMeters = 0.0;
    std::uint32_t activeColumnCount = 0U;
};

// Operator 2: Strictly mass- and energy-conserving Hallet (1979/1996) / Braun et al. (1999) / Herman et al. (2015)
// temperate subglacial abrasion and quarrying with Cuffey & Paterson (2010) marine flotation grounding fjord
// overdeepening and conservative moraine/rock-flour deposition. Guarantees exact 1T == NT bitwise parity.
[[nodiscard]] GlacialTransportStepResult evaluateGlacialAbrasionTransport(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    const columnHydrosphere::HydrosphereErosionClimateContext& climateContext, double durationSeconds,
    std::size_t cellChunkSize, ColumnErosionWorkspace& workspace, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnErosion
