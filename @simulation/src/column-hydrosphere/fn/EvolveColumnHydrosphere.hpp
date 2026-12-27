#pragma once

#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-hydrosphere/schema/ColumnHydrosphereStepSummary.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {

// Evolves authoritative planetary surface water across disconnected and merging spherical basins:
// - Reconstructs unloaded bedrock elevation preserving elastic flexural trench deflection.
// - Applies physical hot-crust boiling, Clausius-Clapeyron evaporation, finite-length atmospheric moisture transport,
//   Hadley/Ferrel/orographic precipitation, and Budyko aridity filtering when applyClimateWeatherCycle is true.
// - Routes surface water with exact Barnes, Callaghan & Wickert (2020, 2021) Fill-Spill-Merge and exact coupled Airy
//   water-load isostasy so every wet basin sits at a machine-precision equipotential while dry sub-zero basins stay
//   dry.
[[nodiscard]] std::expected<ColumnHydrosphereStepSummary, std::string> evolveColumnHydrosphere(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation,
    core::WorkQueue* workQueue = nullptr, bool applyClimateWeatherCycle = true,
    HydrosphereErosionClimateContext* erosionClimateOut = nullptr,
    std::vector<double>* oceanBasalHeatFluxCacheInOut = nullptr,
    columnClimate::StepClimateTransferCache* stepClimateCache = nullptr, double seaIceDurationOverrideSeconds = -1.0);

// Hydrostatically re-levels existing spatial surface water across sub-boiling basins onto fresh post-tectonics and
// post-flexure topography (conserving 100% of spatial water mass, preserving flexuralDeflectionMeters, and clamping
// stranded sea ice on newly emerged or shallowed columns with exact fusion latent heat closure) without running the
// 2D atmospheric weather cycle or Stefan/Hibler sea-ice time integration.
[[nodiscard]] std::expected<void, std::string> relevelHydrostaticSurfaceBasins(planetColumns::PlanetColumns& columns,
                                                                               std::stop_token cancellation = {},
                                                                               core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnHydrosphere
