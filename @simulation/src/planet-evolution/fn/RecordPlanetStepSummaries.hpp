#pragma once

#include "column-aeolian/schema/ColumnAeolianStepSummary.hpp"
#include "column-atmosphere/schema/ColumnAtmosphereStepSummary.hpp"
#include "column-biosphere/schema/ColumnBiosphereStepResult.hpp"
#include "column-erosion/schema/ColumnErosionStepSummary.hpp"
#include "column-flexure/schema/ColumnFlexureStepSummary.hpp"
#include "column-fracture/schema/ColumnFractureResult.hpp"
#include "column-hydrosphere/schema/ColumnHydrosphereStepSummary.hpp"
#include "column-impacts/schema/ColumnImpactStepSummary.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "planet-evolution/schema/PlanetStepInputs.hpp"
#include "planet-evolution/schema/PlanetStepResult.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <cstdint>
#include <expected>
#include <string>

namespace derivean::simulation::planetEvolution::detail {

void accumulateImpactSummary(columnImpacts::ColumnImpactStepSummary& destination,
                             const columnImpacts::ColumnImpactStepSummary& increment) noexcept;

void accumulateAtmosphereSummary(columnAtmosphere::ColumnAtmosphereStepSummary& destination,
                                 const columnAtmosphere::ColumnAtmosphereStepSummary& increment) noexcept;

void accumulateBiosphereSummary(columnBiosphere::ColumnBiosphereStepSummary& destination,
                                const columnBiosphere::ColumnBiosphereStepSummary& increment) noexcept;

void accumulateHydrosphereSummary(columnHydrosphere::ColumnHydrosphereStepSummary& destination,
                                  const columnHydrosphere::ColumnHydrosphereStepSummary& increment) noexcept;

void accumulateErosionSummary(columnErosion::ColumnErosionStepSummary& destination,
                              const columnErosion::ColumnErosionStepSummary& increment) noexcept;

void accumulateAeolianSummary(columnAeolian::ColumnAeolianStepSummary& destination,
                              const columnAeolian::ColumnAeolianStepSummary& increment) noexcept;

void accumulateMantleSummary(columnMantle::ColumnMantleStepSummary& destination,
                             const columnMantle::ColumnMantleStepSummary& increment) noexcept;

void accumulateTectonicsAndFractureSummary(columnTectonics::ColumnTectonicsStepSummary& tectonicsDestination,
                                           columnFracture::ColumnFractureStepSummary& fractureDestination,
                                           const columnTectonics::ColumnTectonicsStepSummary& increment,
                                           std::uint32_t substepImpactFracturedEdges) noexcept;

void accumulateFlexureSummary(columnFlexure::ColumnFlexureStepSummary& destination,
                              const columnFlexure::ColumnFlexureStepSummary& increment) noexcept;

[[nodiscard]] std::expected<void, std::string> recordPlanetStepHistoryEvents(const PlanetStepResult& result,
                                                                             const time::PhysicalInterval& interval,
                                                                             const PlanetStepInputs& inputs);

} // namespace derivean::simulation::planetEvolution::detail
