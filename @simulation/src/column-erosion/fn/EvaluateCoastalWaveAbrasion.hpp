#pragma once

#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnErosion {

struct CoastalAbrasionStepResult {
    double transportedCrustMassKilograms = 0.0;
    double maximumCoastalRetreatMeters = 0.0;
    std::uint32_t activeCoastalEdgeCount = 0U;
};

// Operator 2: Strictly mass- and energy-conserving Sunamura (1992) / Anderson et al. (1999) / Ashton et al. (2001)
// wave-energy-driven coastal abrasion and selective margin indentation via pairwise antisymmetric edge transfers
// gathered in deterministic incident-edge order (exact 1T == NT bitwise parity).
[[nodiscard]] CoastalAbrasionStepResult evaluateCoastalWaveAbrasion(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    double midpointElapsedSeconds, double durationSeconds, std::size_t cellChunkSize, std::size_t edgeChunkSize,
    ColumnErosionWorkspace& workspace, core::WorkQueue* workQueue = nullptr,
    const columnClimate::TwoDimensionalSurfaceWindField* precomputedSurfaceWindField = nullptr);

} // namespace derivean::simulation::columnErosion
