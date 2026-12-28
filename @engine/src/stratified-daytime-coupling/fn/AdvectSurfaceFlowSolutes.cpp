#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"

#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

void advectSurfaceFlowSolutesAlongEdges(const CoupledSurfaceFlowTarget& target,
                                        const std::vector<double>& preStepMobileVolumesCubicMeters,
                                        const std::vector<double>& edgeVolumeFluxesCubicMeters,
                                        const std::vector<double>& boundaryVolumeFluxesCubicMeters,
                                        CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut) {
    if (!target.isValid() || target.cellDissolvedSoluteMassKilogramsPerSquareMeter == nullptr) {
        return;
    }
    const std::size_t cellCount = target.state->cells.size();
    const std::size_t edgeCount = target.graph->edges.size();
    if (preStepMobileVolumesCubicMeters.size() != cellCount || edgeVolumeFluxesCubicMeters.size() != edgeCount) {
        return;
    }
    const bool hasBoundaryFluxes = boundaryVolumeFluxesCubicMeters.size() == cellCount;

    auto& soluteArealMasses = *target.cellDissolvedSoluteMassKilogramsPerSquareMeter;
    std::vector<double> totalOutflowVolumeByCell(cellCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const double edgeFlux = edgeVolumeFluxesCubicMeters[edgeIndex];
        if (edgeFlux > 0.0) {
            totalOutflowVolumeByCell[target.graph->edges[edgeIndex].firstCellIndex] += edgeFlux;
        } else if (edgeFlux < 0.0) {
            totalOutflowVolumeByCell[target.graph->edges[edgeIndex].secondCellIndex] += (-edgeFlux);
        }
    }
    if (hasBoundaryFluxes) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double boundaryOutflowVolume = std::max(0.0, -boundaryVolumeFluxesCubicMeters[cellIndex]);
            totalOutflowVolumeByCell[cellIndex] += boundaryOutflowVolume;
        }
    }

    std::vector<std::array<world::CompensatedSum, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>
        soluteMassDeltaByCell(cellCount);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const double edgeFlux = edgeVolumeFluxesCubicMeters[edgeIndex];
        if (edgeFlux == 0.0) {
            continue;
        }
        const std::size_t donorIndex = edgeFlux > 0.0 ? target.graph->edges[edgeIndex].firstCellIndex
                                                      : target.graph->edges[edgeIndex].secondCellIndex;
        const std::size_t receiverIndex = edgeFlux > 0.0 ? target.graph->edges[edgeIndex].secondCellIndex
                                                         : target.graph->edges[edgeIndex].firstCellIndex;
        const double donorPreVolume = preStepMobileVolumesCubicMeters[donorIndex];
        if (!(donorPreVolume > 0.0)) {
            continue;
        }
        const double outflowScale = totalOutflowVolumeByCell[donorIndex] > donorPreVolume
                                        ? (donorPreVolume / totalOutflowVolumeByCell[donorIndex])
                                        : 1.0;
        const double transferFraction = std::clamp((std::abs(edgeFlux) * outflowScale) / donorPreVolume, 0.0, 1.0);
        const double donorArea = target.graph->cellAreasSquareMeters[donorIndex];
        for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
             ++speciesIndex) {
            const double movedSoluteMassKilograms =
                std::max(0.0, soluteArealMasses[donorIndex][speciesIndex]) * donorArea * transferFraction;
            world::accumulate(soluteMassDeltaByCell[donorIndex][speciesIndex], -movedSoluteMassKilograms);
            world::accumulate(soluteMassDeltaByCell[receiverIndex][speciesIndex], movedSoluteMassKilograms);
        }
    }

    std::array<world::CompensatedSum, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> openBoundaryNetSolutes{};
    if (hasBoundaryFluxes) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double boundaryOutflowVolume = std::max(0.0, -boundaryVolumeFluxesCubicMeters[cellIndex]);
            const double preVolume = preStepMobileVolumesCubicMeters[cellIndex];
            if (!(boundaryOutflowVolume > 0.0) || !(preVolume > 0.0)) {
                continue;
            }
            const double outflowScale = totalOutflowVolumeByCell[cellIndex] > preVolume
                                            ? (preVolume / totalOutflowVolumeByCell[cellIndex])
                                            : 1.0;
            const double boundaryOutTransferFraction =
                std::clamp((boundaryOutflowVolume * outflowScale) / preVolume, 0.0, 1.0);
            const double cellArea = target.graph->cellAreasSquareMeters[cellIndex];
            for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
                 ++speciesIndex) {
                const double exportedSoluteKilograms =
                    std::max(0.0, soluteArealMasses[cellIndex][speciesIndex]) * cellArea * boundaryOutTransferFraction;
                world::accumulate(soluteMassDeltaByCell[cellIndex][speciesIndex], -exportedSoluteKilograms);
                world::accumulate(openBoundaryNetSolutes[speciesIndex], -exportedSoluteKilograms);
            }
        }
    }

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = std::max(target.graph->cellAreasSquareMeters[cellIndex], 1.0e-12);
        for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
             ++speciesIndex) {
            const double oldMassKilograms = std::max(0.0, soluteArealMasses[cellIndex][speciesIndex]) * cellArea;
            soluteArealMasses[cellIndex][speciesIndex] =
                std::max(0.0, oldMassKilograms + world::combined(soluteMassDeltaByCell[cellIndex][speciesIndex])) /
                cellArea;
        }
    }
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        boundaryFluxesInOut.surfaceFlowOpenBoundarySoluteMassKilograms[speciesIndex] +=
            world::combined(openBoundaryNetSolutes[speciesIndex]);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
