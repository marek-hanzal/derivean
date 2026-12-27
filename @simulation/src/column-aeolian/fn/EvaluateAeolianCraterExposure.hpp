#pragma once

#include "column-aeolian/fn/EvaluateAeolianMoistureAndBedformLaws.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnAeolian::detail {

// Evaluates per-column aeolian crater abrasion exposure in [0, 1] for impact catalog resurfacing without creating any
// dependency cycle from column-impacts back to column-aeolian:
//   - Subaerial gating (0.0 on ocean/lake columns and below unrouted sea level via workspace.cellSubaerialExposure).
//   - Cryosphere sheltering (0.0 under consolidated sea ice, terrestrial snowpack, or continental glaciers matching
//     EvaluateColumnAeolianTransport.cpp).
//   - Raupach (1993) / Okin (2008) cube-law vegetation shear-stress partitioning attenuation R_veg^3 when enabled.
inline void populateColumnAeolianCraterExposure(
    const planetColumns::PlanetColumns& columns, std::span<const double> cellSubaerialExposure,
    const columnHydrosphere::HydrosphereErosionClimateContext* climateContext, std::size_t cellChunkSize,
    std::vector<float>& exposureOut, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    exposureOut.assign(cellCount, 0.0F);
    if (cellCount == 0U || cellSubaerialExposure.size() != cellCount) {
        return;
    }
    const bool hasValidClimate = climateContext != nullptr && climateContext->valid;
    const bool enableBiosphere = columns.parameters.enableBiosphere;
    float* exposureData = exposureOut.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                const double subaerialExposure = std::clamp(cellSubaerialExposure[cellIndex], 0.0, 1.0);
                if (!(subaerialExposure > 0.0)) {
                    exposureData[cellIndex] = 0.0F;
                    continue;
                }
                const double seaIceCover = cellIndex < columns.surfaceIceFraction.size()
                                               ? std::clamp(columns.surfaceIceFraction[cellIndex], 0.0, 1.0)
                                               : 0.0;
                const double snowCover =
                    (hasValidClimate && cellIndex < climateContext->equilibriumSnowIceFraction.size())
                        ? std::clamp(static_cast<double>(climateContext->equilibriumSnowIceFraction[cellIndex]), 0.0,
                                     1.0)
                        : 0.0;
                const double glacierCover =
                    (hasValidClimate && cellIndex < climateContext->equilibriumGlacierFraction.size())
                        ? std::clamp(static_cast<double>(climateContext->equilibriumGlacierFraction[cellIndex]), 0.0,
                                     1.0)
                        : 0.0;
                const double cryosphereCover = std::max(seaIceCover, std::max(snowCover, glacierCover));
                const double iceFreeFraction = std::clamp(1.0 - cryosphereCover, 0.0, 1.0);
                if (!(iceFreeFraction > 0.0)) {
                    exposureData[cellIndex] = 0.0F;
                    continue;
                }

                double vegetationExposure = 1.0;
                if (enableBiosphere && cellIndex < columns.vegetationCarbonMassKilograms.size()) {
                    const double vegetationCarbon = columns.vegetationCarbonMassKilograms[cellIndex];
                    if (vegetationCarbon > 0.0) {
                        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                        const double leafAreaIndex =
                            columnBiosphere::evaluateColumnVegetationTraits(vegetationCarbon / cellArea).leafAreaIndex;
                        const double stressRatio = evaluateAeolianVegetationStressRatio(leafAreaIndex);
                        vegetationExposure = stressRatio * stressRatio * stressRatio;
                    }
                }
                exposureData[cellIndex] =
                    static_cast<float>(std::clamp(subaerialExposure * iceFreeFraction * vegetationExposure, 0.0, 1.0));
            }
        });
}

} // namespace derivean::simulation::columnAeolian::detail
