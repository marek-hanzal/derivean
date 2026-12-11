#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cstddef>
#include <span>

namespace derivean::simulation::secularThermal {

// Prepares or refreshes cached SCVT edge ratios, 6-tap gather stencils, and solver scratch buffers.
void prepareMantleConvectionWorkspace(const sphere::VoronoiSphereGrid& grid, MantleConvectionWorkspace& workspace);

inline void applyDualLayerMantleEnergyDeltas(const sphere::VoronoiSphereGrid& grid,
                                             const MantleConvectionWorkspace& workspace,
                                             std::span<double> upperMantleEnthalpiesInOut,
                                             std::span<double> lowerMantleEnthalpiesInOut) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
        upperMantleEnthalpiesInOut[cellIndex] += workspace.upperEnergyDeltasJoules[cellIndex] * inverseArea;
        lowerMantleEnthalpiesInOut[cellIndex] += workspace.lowerEnergyDeltasJoules[cellIndex] * inverseArea;
    }
}

} // namespace derivean::simulation::secularThermal
