#pragma once

#include "column-atmosphere/schema/ColumnAtmosphereStepSummary.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-evolution/schema/PlanetStepInputs.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetEvolution::detail {

[[nodiscard]] std::expected<void, std::string> synchronizeSurfaceGenerationParityAfterThermal(
    planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue);

[[nodiscard]] std::expected<void, std::string> completePostCatalogThermalAndParitySynchronization(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& substepInterval,
    const time::PhysicalInterval& deferredSecondThermalHalf, double substepSurfaceTransportedMassKilograms,
    const PlanetStepInputs& inputs, columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut,
    columnClimate::StepClimateTransferCache* stepClimateCache = nullptr);

} // namespace derivean::simulation::planetEvolution::detail
