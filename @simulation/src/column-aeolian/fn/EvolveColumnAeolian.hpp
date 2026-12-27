#pragma once

#include "column-aeolian/schema/ColumnAeolianStepSummary.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/schema/BedrockElevationRefreshHook.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnAeolian {

// Advances dry planetary aeolian wind transport & eolian relief smoothing across solid subaerial Voronoi columns
// (Shao & Lu 2000; Kok et al. 2012; Golombek et al. 2006, 2014). Suppresses dry erosion on ocean/sea-ice-submerged
// columns via exact hypsometric sea-level filling, drives transport off crustal Airy relief above a consolidated
// bedrock floor (preventing Pratt mantle-plume crust stripping), transports silicate regolith (basalt + felsic) with
// surface-skin enthalpy while leaving dense metallic iron lag immobile, optionally exports per-column subaerial,
// cryosphere-free, and vegetation-sheltered crater abrasion exposure for impact catalog evolution, and strictly
// conserves basalt, felsic, surface-iron mass and crustal internal energy with exact 1T == NT bitwise parity and
// zero-cost vacuum/magma-ocean invariance.
[[nodiscard]] std::expected<ColumnAeolianStepSummary, std::string> evolveColumnAeolian(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr,
    const columnHydrosphere::HydrosphereErosionClimateContext* climateContext = nullptr,
    std::vector<float>* cellStepAeolianCraterExposureOut = nullptr,
    const planetColumns::BedrockElevationRefreshHook* bedrockRefreshHook = nullptr);

} // namespace derivean::simulation::columnAeolian
