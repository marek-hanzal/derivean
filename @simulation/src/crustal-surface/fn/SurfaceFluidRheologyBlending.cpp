#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalSurface {

void injectScheduledSurfaceFluidSource(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                       double radiusSquaredSquareMeters, std::span<const double> bedElevationMeters,
                                       const SurfaceFluidScheduledInjection& injection,
                                       SurfaceFluidTransportWorkspace& workspace, std::vector<std::uint8_t>& isMobile,
                                       std::vector<std::uint32_t>& mobileCells, std::size_t& mobileCellCountInOut,
                                       double& maximumMobileThicknessMetersInOut, bool trackSparseMobileList) {
    if (injection.distribution == nullptr || !(injection.emergingFluidVolumeCubicMeters > 0.0)) {
        return;
    }
    const auto& distribution = *injection.distribution;
    const std::size_t activeSpeciesCount = workspace.activeSpeciesCount;
    const bool updateFreeSurface = !bedElevationMeters.empty() && !workspace.freeSurfaceMeters.empty();
    for (std::size_t slot = 0U; slot < distribution.sourceCells.size(); ++slot) {
        const std::uint32_t cellIndex = distribution.sourceCells[slot];
        const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        if (!(cellArea > 0.0)) {
            continue;
        }
        const double addedThickness =
            (injection.emergingFluidVolumeCubicMeters * distribution.sourceWeights[slot]) / cellArea;
        if (!(addedThickness > 0.0)) {
            continue;
        }
        const double existingThickness = workspace.thicknessMeters[cellIndex];
        const double combinedThickness = existingThickness + addedThickness;
        if (!(existingThickness > 0.0)) {
            workspace.temperatureKelvin[cellIndex] = injection.sourceTemperatureKelvin;
            workspace.sourceTemperatureKelvin[cellIndex] = injection.sourceTemperatureKelvin;
            workspace.cellRheology[cellIndex] = injection.rheology;
        } else {
            workspace.temperatureKelvin[cellIndex] = (existingThickness * workspace.temperatureKelvin[cellIndex] +
                                                      addedThickness * injection.sourceTemperatureKelvin) /
                                                     combinedThickness;
            workspace.sourceTemperatureKelvin[cellIndex] =
                (existingThickness * workspace.sourceTemperatureKelvin[cellIndex] +
                 addedThickness * injection.sourceTemperatureKelvin) /
                combinedThickness;
            if (!surfaceFluidRheologyPrimaryFieldsEqual(workspace.cellRheology[cellIndex], injection.rheology)) {
                WeightedSurfaceFluidRheologyAccumulator addedRheology{};
                accumulateWeightedSurfaceFluidRheology(addedRheology, injection.rheology, addedThickness);
                blendSurfaceFluidCellRheology(workspace.cellRheology[cellIndex], existingThickness, addedRheology,
                                              combinedThickness);
            }
        }

        double* cellSpecies =
            workspace.speciesThicknessMeters.data() + static_cast<std::size_t>(cellIndex) * activeSpeciesCount;
        for (std::uint32_t speciesIndex = 0U; speciesIndex < injection.speciesCount; ++speciesIndex) {
            const std::uint32_t activeSlot = injection.activeSpeciesSlots[speciesIndex];
            if (activeSlot < activeSpeciesCount) {
                cellSpecies[activeSlot] += addedThickness * injection.speciesVolumeFractions[speciesIndex];
            }
        }
        double updatedThickness = 0.0;
        for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
            updatedThickness += cellSpecies[activeSlot];
        }
        workspace.thicknessMeters[cellIndex] = updatedThickness;
        if (updateFreeSurface) {
            workspace.freeSurfaceMeters[cellIndex] = bedElevationMeters[cellIndex] + updatedThickness;
        }
        workspace.isActive[cellIndex] = 1U;
        if (!workspace.isPendingMobile.empty()) {
            workspace.isPendingMobile[cellIndex] = 0U;
            workspace.pendingRemainingTimeSeconds[cellIndex] = 0.0;
        }
        if (!isMobile.empty()) {
            const bool newlyMobile =
                updatedThickness > 1.0e-6 &&
                workspace.temperatureKelvin[cellIndex] > workspace.cellRheology[cellIndex].lockupTemperatureKelvin;
            if (newlyMobile && isMobile[cellIndex] == 0U) {
                isMobile[cellIndex] = 1U;
                ++mobileCellCountInOut;
                if (trackSparseMobileList) {
                    mobileCells.push_back(cellIndex);
                }
            }
            if (isMobile[cellIndex] != 0U) {
                maximumMobileThicknessMetersInOut = std::max(maximumMobileThicknessMetersInOut, updatedThickness);
            }
        }
    }
}

} // namespace derivean::simulation::crustalSurface
