#pragma once

#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Conserves mass and thermal energy of a ballistic ejecta voxel landing directly into active liquid fluid
// instead of writing invisible solid columns into depositedVoxelPatches.
[[nodiscard]] inline bool absorbLandedEjectaIntoSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const surfaceBolides::LandedLiquidEjectaPacket& packet) noexcept {
    if (!patch.hasActiveMobileFlow || !patch.sharedGraph ||
        patch.state.cells.size() != patch.cellDirectionsUnit.size() || !(packet.volumeCubicMeters > 0.0) ||
        !(packet.massKilograms > 0.0)) {
        return false;
    }
    const glm::dvec3 landingDirection = glm::normalize(packet.landingDirectionUnit);
    double bestDot = -2.0;
    std::size_t bestCellIndex = patch.state.cells.size();
    for (std::size_t cellIndex = 0U; cellIndex < patch.cellDirectionsUnit.size(); ++cellIndex) {
        const double dotProduct = glm::dot(patch.cellDirectionsUnit[cellIndex], landingDirection);
        if (dotProduct > bestDot) {
            bestDot = dotProduct;
            bestCellIndex = cellIndex;
        }
    }
    const double maximumCellRadiusMeters = 1.5 * patch.cellSpacingMeters;
    const double angularLimit = maximumCellRadiusMeters / std::max(patch.planetRadiusMeters, 10'000.0);
    if (bestCellIndex >= patch.state.cells.size() || std::acos(std::clamp(bestDot, -1.0, 1.0)) > angularLimit) {
        return false;
    }
    auto& cell = patch.state.cells[bestCellIndex];
    if (!(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
        return false;
    }
    const double cellArea = patch.sharedGraph->cellAreasSquareMeters[bestCellIndex];
    const double fluidDensity = std::max(cell.densityKilogramsPerCubicMeter, 500.0);
    const double existingMassKilograms = fluidDensity * cell.mobileDepthMeters * cellArea;
    const double existingHeatCapacity =
        existingMassKilograms * std::max(cell.specificHeatCapacityJoulesPerKilogramKelvin, 100.0);
    const double ejectaHeatCapacity =
        packet.massKilograms * std::max(packet.specificHeatJoulesPerKilogramKelvin, 100.0);
    const double addedDepthMeters = packet.massKilograms / (fluidDensity * std::max(cellArea, 1.0e-6));
    const double kineticHeatJoules =
        0.25 * packet.massKilograms * packet.impactSpeedMetersPerSecond * packet.impactSpeedMetersPerSecond;

    cell.mobileDepthMeters += addedDepthMeters;
    const double totalHeatCapacity = existingHeatCapacity + ejectaHeatCapacity;
    if (totalHeatCapacity > 0.0) {
        cell.temperatureKelvin = (existingHeatCapacity * cell.temperatureKelvin +
                                  ejectaHeatCapacity * packet.temperatureKelvin + kineticHeatJoules) /
                                 totalHeatCapacity;
        if (cell.liquidusTemperatureKelvin > cell.solidusTemperatureKelvin) {
            cell.liquidMassFraction = std::clamp((cell.temperatureKelvin - cell.solidusTemperatureKelvin) /
                                                     (cell.liquidusTemperatureKelvin - cell.solidusTemperatureKelvin),
                                                 0.0, 1.0);
        }
        if (bestCellIndex < patch.cellSkinTemperaturesKelvin.size()) {
            patch.cellSkinTemperaturesKelvin[bestCellIndex] =
                std::max(patch.cellSkinTemperaturesKelvin[bestCellIndex], cell.temperatureKelvin);
        }
    }
    patch.hasExternalPhysicalInput = true;
    markCommittedTileStateDigest(patch);
    return true;
}

} // namespace derivean::engine::surfaceFlowPatch
