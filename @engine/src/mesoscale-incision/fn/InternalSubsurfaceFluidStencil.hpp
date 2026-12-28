#pragma once

#include "mesoscale-incision/fn/InternalMesoscaleGridHelpers.hpp"
#include "mesoscale-incision/schema/MesoscaleTileSolverWorkspace.hpp"
#include "mesoscale-incision/schema/PorousPermeabilityField.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::mesoscaleIncision::detail {

inline void buildSubsurfaceHarmonicConductivityStencil(std::uint32_t gridSide, bool useFixedHeadOuterBoundary,
                                                       const PorousPermeabilityField& field,
                                                       SubsurfaceFluidStencil& stencil) {
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    stencil.eastHarmonicConductivity.assign(nodeCount, 0.0);
    stencil.southHarmonicConductivity.assign(nodeCount, 0.0);
    stencil.activeNodesDescendingBase.clear();
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            if (field.activePermeableMask[nodeIndex] == 0U) {
                continue;
            }
            if (!(useFixedHeadOuterBoundary && isGridPerimeterNode(rowIndex, columnIndex, gridSide))) {
                stencil.activeNodesDescendingBase.push_back(nodeIndex);
            }
            const double conductivity = field.effectiveHorizontalConductivityMetersPerSecond[nodeIndex];
            if (columnIndex + 1U < gridSide && field.activePermeableMask[nodeIndex + 1U] != 0U) {
                const double eastConductivity = field.effectiveHorizontalConductivityMetersPerSecond[nodeIndex + 1U];
                const double sumConductivity = conductivity + eastConductivity;
                if (sumConductivity > 0.0) {
                    stencil.eastHarmonicConductivity[nodeIndex] =
                        (2.0 * conductivity * eastConductivity) / sumConductivity;
                }
            }
            if (rowIndex + 1U < gridSide && field.activePermeableMask[nodeIndex + gridSide] != 0U) {
                const double southConductivity =
                    field.effectiveHorizontalConductivityMetersPerSecond[nodeIndex + gridSide];
                const double sumConductivity = conductivity + southConductivity;
                if (sumConductivity > 0.0) {
                    stencil.southHarmonicConductivity[nodeIndex] =
                        (2.0 * conductivity * southConductivity) / sumConductivity;
                }
            }
        }
    }
    // Sort active interior nodes strictly downhill by sealing base elevation (deterministic nodeIndex tie-break) so
    // steep kinematic flank flows converge in a single downhill nonlinear pass without Picard oscillation.
    std::sort(stencil.activeNodesDescendingBase.begin(), stencil.activeNodesDescendingBase.end(),
              [&](std::uint32_t leftIndex, std::uint32_t rightIndex) noexcept {
                  const double leftBase = field.sealingBaseElevationMeters[leftIndex];
                  const double rightBase = field.sealingBaseElevationMeters[rightIndex];
                  if (leftBase != rightBase) {
                      return leftBase > rightBase;
                  }
                  return leftIndex < rightIndex;
              });
}

} // namespace derivean::engine::mesoscaleIncision::detail
