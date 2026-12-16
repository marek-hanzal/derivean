#include "crustal-surface/fn/SelectVolcanicVentCells.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {

void condenseVolcanicVolatileApron(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double radiusSquared,
                                   const VolcanicVentDistribution& vent,
                                   const crustalTectonics::VolcanicColumnEruptionRecord& record,
                                   CrustalSurfaceState& stateInOut) {
    if (record.volatileComponent == 0U || !(record.volatileExsolvedVolumeCubicMeters > 0.0) ||
        !(record.volatileCondensationTemperatureKelvin > 0.0)) {
        return;
    }
    // Ballistic vacuum-plume condensation efficiency on cool (< condensation temperature) vent flanks
    // (Kargel et al. 1999, see docs/credits.md).
    constexpr double localVolatileCondensationEfficiency = 0.015;
    std::vector<std::uint32_t> apronCells;
    std::vector<double> apronWeights;
    double apronWeightSum = 0.0;
    const auto effectiveSurfaceTemperatureKelvin = [&](std::uint32_t candidateCell) noexcept -> double {
        return std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[candidateCell]),
                        static_cast<double>(stateInOut.activeLavaTemperatureKelvin[candidateCell]));
    };
    const auto considerCell = [&](std::uint32_t candidateCell, double weight) {
        if (effectiveSurfaceTemperatureKelvin(candidateCell) >= record.volatileCondensationTemperatureKelvin) {
            return;
        }
        if (std::find(apronCells.begin(), apronCells.end(), candidateCell) != apronCells.end()) {
            return;
        }
        apronCells.push_back(candidateCell);
        apronWeights.push_back(weight);
        apronWeightSum += weight;
    };
    for (std::uint32_t ventCell : vent.ventCells) {
        if (effectiveSurfaceTemperatureKelvin(ventCell) < record.volatileCondensationTemperatureKelvin) {
            considerCell(ventCell, 1.0);
        } else {
            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[ventCell];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                considerCell(surfaceGrid.cellNeighborIndices[ventCell][slot], 0.35);
            }
        }
    }
    if (!(apronWeightSum > 0.0)) {
        return;
    }
    const double condensedVolumeCubicMeters =
        record.volatileExsolvedVolumeCubicMeters * localVolatileCondensationEfficiency;
    const std::uint8_t volatileKey = static_cast<std::uint8_t>(std::min<std::uint32_t>(record.volatileComponent, 255U));
    for (std::size_t slot = 0U; slot < apronCells.size(); ++slot) {
        const std::uint32_t cell = apronCells[slot];
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
        if (!(cellArea > 0.0)) {
            continue;
        }
        const double condensateThickness =
            (condensedVolumeCubicMeters * (apronWeights[slot] / apronWeightSum)) / cellArea;
        const double existingCap =
            std::max(static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cell]), 0.0);
        mixLayerComposition(stateInOut, surfaceCapLayerIndex, cell, existingCap, condensateThickness, volatileKey, 0U,
                            0.0);
    }
}

} // namespace derivean::simulation::crustalSurface
