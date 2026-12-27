#pragma once

#include "column-erosion/schema/ColumnErosionStepSummary.hpp"
#include "column-erosion/schema/ColumnErosionSurfaceResurfacingOutput.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/schema/BedrockElevationRefreshHook.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnErosion {

// Evolves strictly mass- and energy-conserving deep-time fluvial stream-power incision/deposition and wave-energy-
// driven coastal cliff abrasion on PlanetColumns without modifying cratonicKeelThicknessMeters or
// relaxedCrustalMassPerAreaKilogramsPerSquareMeter so incised valleys rebound and prograding shelves flex lithosphere.
[[nodiscard]] std::expected<ColumnErosionStepSummary, std::string> evolveColumnSurfaceErosion(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    const columnHydrosphere::HydrosphereErosionClimateContext& climateContext, std::stop_token cancellation,
    core::WorkQueue* workQueue = nullptr, ColumnErosionSurfaceResurfacingOutput* surfaceResurfacingOut = nullptr,
    const planetColumns::BedrockElevationRefreshHook* bedrockRefreshHook = nullptr);

} // namespace derivean::simulation::columnErosion
