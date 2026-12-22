#pragma once

#include "column-impacts/schema/AdvectedCellImpactState.hpp"
#include "column-impacts/schema/ColumnImpactAdvectionParameters.hpp"
#include "column-impacts/schema/ColumnImpactAdvectionWorkspace.hpp"
#include "column-impacts/schema/ColumnImpactSurfaceResurfacing.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnImpacts::detail {

[[nodiscard]] ColumnImpactAdvectionParameters prepareColumnImpactAdvectionParametersAndSynchronizeBands(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    const ColumnImpactSurfaceResurfacing& surfaceResurfacing, core::WorkQueue* workQueue);

[[nodiscard]] bool prepareColumnImpactAdvectionWorkspace(const planetColumns::PlanetColumns& columns,
                                                         std::size_t chunkSize,
                                                         ColumnImpactAdvectionWorkspace& workspace,
                                                         core::WorkQueue* workQueue);

void advectMovingCellImpactStateMidpoint(const planetColumns::PlanetColumns& columns,
                                         const ColumnImpactAdvectionWorkspace& workspace,
                                         const ColumnImpactAdvectionParameters& parameters, std::uint32_t cellIndex,
                                         std::uint32_t& triangleHintInOut,
                                         AdvectedCellImpactState& stateInOut) noexcept;

void resetMoltenCellImpactCatalog(crustalImpacts::ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                  std::uint32_t previousGeneration, const core::Vector3Double& cellDirection) noexcept;

void applyCellSurfaceResurfacingAndRelaxation(planetColumns::PlanetColumns& columns,
                                              const ColumnImpactAdvectionParameters& parameters,
                                              const ColumnImpactSurfaceResurfacing& surfaceResurfacing,
                                              std::uint32_t cellIndex, double competence,
                                              const core::Vector3Double& cellDirection, float sourceOriginX,
                                              float sourceOriginY, float sourceOriginZ,
                                              AdvectedCellImpactState& state) noexcept;

} // namespace derivean::simulation::columnImpacts::detail
