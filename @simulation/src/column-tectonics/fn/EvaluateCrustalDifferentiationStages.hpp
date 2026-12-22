#pragma once

#include "column-tectonics/schema/CellDifferentiationCommitInputs.hpp"
#include "column-tectonics/schema/CellDifferentiationDelta.hpp"
#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "column-tectonics/schema/CrustalDifferentiationParameters.hpp"
#include "column-tectonics/schema/CrustalDifferentiationWorkspace.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics::detail {

[[nodiscard]] double computeAmbientReferenceMantleTemperatureKelvin(const planetColumns::PlanetColumns& columns,
                                                                    double meanMantleTemperatureKelvin,
                                                                    CrustalDifferentiationWorkspace& workspace,
                                                                    core::WorkQueue* workQueue);

void evaluateCellRidgeAndDecompressionMagmatism(const planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                                const CrustalDifferentiationParameters& parameters,
                                                CrustalDifferentiationWorkspace& workspace,
                                                CellDifferentiationDelta& delta) noexcept;

void evaluateCellArcheanCratonNucleation(const planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                         const CrustalDifferentiationParameters& parameters,
                                         CrustalDifferentiationWorkspace& workspace,
                                         CellDifferentiationDelta& delta) noexcept;

void evaluateCellSubductionAndDelamination(const planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                           const CrustalDifferentiationParameters& parameters,
                                           CrustalDifferentiationWorkspace& workspace,
                                           CellDifferentiationDelta& delta) noexcept;

void routeCellSubductionArcMagma(const planetColumns::PlanetColumns& columns,
                                 const planetColumns::CompactColumnGridGeometry& compactGeometry, std::size_t cellIndex,
                                 CrustalDifferentiationWorkspace& workspace, CellDifferentiationDelta& delta) noexcept;

void computeIncomingArcLimiters(const planetColumns::PlanetColumns& columns,
                                const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                CrustalDifferentiationWorkspace& workspace, core::WorkQueue* workQueue);

void commitCellDifferentiationColumnState(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                          const CellDifferentiationCommitInputs& commitInputs,
                                          ColumnSurfaceResurfacingOutput* surfaceResurfacingOut) noexcept;

void gatherAndCommitCrustalDifferentiationPass(planetColumns::PlanetColumns& columns,
                                               const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                               bool hasAnyActiveArc, CrustalDifferentiationWorkspace& workspace,
                                               ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue,
                                               ColumnSurfaceResurfacingOutput* surfaceResurfacingOut);

} // namespace derivean::simulation::columnTectonics::detail
