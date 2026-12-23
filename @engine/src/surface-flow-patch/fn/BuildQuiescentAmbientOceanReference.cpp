#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {

QuiescentAmbientOceanReference buildQuiescentAmbientOceanReference(const LocalSurfaceFlowPatch& patch) noexcept {
    if (patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water || !patch.hasActiveMobileFlow ||
        patch.state.cells.empty()) {
        return {};
    }
    simulation::surfaceFlow::SurfaceFlowCellState averageCell{};
    averageCell.densityKilogramsPerCubicMeter = 0.0;
    averageCell.specificHeatCapacityJoulesPerKilogramKelvin = 0.0;
    averageCell.thermalConductivityWattsPerMeterKelvin = 0.0;
    averageCell.latentHeatOfFusionJoulesPerKilogram = 0.0;
    averageCell.solidusTemperatureKelvin = 0.0;
    averageCell.liquidusTemperatureKelvin = 0.0;
    averageCell.surfaceEmissivity = 0.0;
    averageCell.surfaceAlbedo = 0.0;
    averageCell.solarIrradianceWattsPerSquareMeter = 0.0;
    averageCell.substrateConductanceWattsPerSquareMeterKelvin = 0.0;
    averageCell.substrateTemperatureKelvin = 0.0;
    std::size_t wetCount = 0U;
    double meanBulkTemperatureKelvin = 0.0;
    double meanInitialSkinTemperatureKelvin = 0.0;
    double meanDepthMeters = 0.0;
    const bool hasInitialSkinTemperatures = patch.cellSkinTemperaturesKelvin.size() == patch.state.cells.size();
    for (std::size_t cellIndex = 0U; cellIndex < patch.state.cells.size(); ++cellIndex) {
        const auto& cell = patch.state.cells[cellIndex];
        if (cell.mobileDepthMeters <= 0.05 || cell.liquidMassFraction <= 0.1) {
            continue;
        }
        const double cellInitialSkinTemperatureKelvin =
            (hasInitialSkinTemperatures && std::isfinite(patch.cellSkinTemperaturesKelvin[cellIndex]) &&
             patch.cellSkinTemperaturesKelvin[cellIndex] > 0.0)
                ? std::clamp(patch.cellSkinTemperaturesKelvin[cellIndex], 1.0, cell.temperatureKelvin)
                : cell.temperatureKelvin;
        meanBulkTemperatureKelvin += cell.temperatureKelvin;
        meanInitialSkinTemperatureKelvin += cellInitialSkinTemperatureKelvin;
        meanDepthMeters += cell.mobileDepthMeters;
        averageCell.densityKilogramsPerCubicMeter += cell.densityKilogramsPerCubicMeter;
        averageCell.specificHeatCapacityJoulesPerKilogramKelvin += cell.specificHeatCapacityJoulesPerKilogramKelvin;
        averageCell.thermalConductivityWattsPerMeterKelvin += cell.thermalConductivityWattsPerMeterKelvin;
        averageCell.latentHeatOfFusionJoulesPerKilogram += cell.latentHeatOfFusionJoulesPerKilogram;
        averageCell.solidusTemperatureKelvin += cell.solidusTemperatureKelvin;
        averageCell.liquidusTemperatureKelvin += cell.liquidusTemperatureKelvin;
        averageCell.surfaceEmissivity += cell.surfaceEmissivity;
        averageCell.surfaceAlbedo += cell.surfaceAlbedo;
        averageCell.solarIrradianceWattsPerSquareMeter += cell.solarIrradianceWattsPerSquareMeter;
        averageCell.substrateConductanceWattsPerSquareMeterKelvin += cell.substrateConductanceWattsPerSquareMeterKelvin;
        averageCell.substrateTemperatureKelvin += cell.substrateTemperatureKelvin;
        ++wetCount;
    }
    if (wetCount == 0U) {
        return {};
    }
    const double inverseCount = 1.0 / static_cast<double>(wetCount);
    meanBulkTemperatureKelvin *= inverseCount;
    meanInitialSkinTemperatureKelvin *= inverseCount;
    meanDepthMeters *= inverseCount;
    averageCell.densityKilogramsPerCubicMeter *= inverseCount;
    averageCell.specificHeatCapacityJoulesPerKilogramKelvin *= inverseCount;
    averageCell.thermalConductivityWattsPerMeterKelvin *= inverseCount;
    averageCell.latentHeatOfFusionJoulesPerKilogram *= inverseCount;
    averageCell.solidusTemperatureKelvin *= inverseCount;
    averageCell.liquidusTemperatureKelvin *= inverseCount;
    averageCell.surfaceEmissivity *= inverseCount;
    averageCell.surfaceAlbedo *= inverseCount;
    averageCell.solarIrradianceWattsPerSquareMeter *= inverseCount;
    averageCell.substrateConductanceWattsPerSquareMeterKelvin *= inverseCount;
    averageCell.substrateTemperatureKelvin *= inverseCount;
    if (!(meanBulkTemperatureKelvin > averageCell.solidusTemperatureKelvin) ||
        !(averageCell.liquidusTemperatureKelvin > averageCell.solidusTemperatureKelvin)) {
        return {};
    }

    const double clampedInitialSkinTemperatureKelvin =
        std::clamp(meanInitialSkinTemperatureKelvin, 1.0, meanBulkTemperatureKelvin);
    return QuiescentAmbientOceanReference{
        .valid = true,
        .referenceCell = averageCell,
        .referenceBulkTemperatureKelvin = meanBulkTemperatureKelvin,
        .referenceInitialSkinTemperatureKelvin = clampedInitialSkinTemperatureKelvin,
        .referenceDepthMeters = meanDepthMeters,
        .spaceTemperatureKelvin = std::max(0.0, patch.solverConfiguration.spaceTemperatureKelvin),
        .greenhouseBlanketingFactor =
            std::isfinite(patch.greenhouseBlanketingFactor) ? std::max(patch.greenhouseBlanketingFactor, 1.0) : 1.0,
        .cachedCanonicalSubsteps = 0U,
        .cachedElapsedSeconds = 0.0,
        .cachedBulkTemperatureKelvin = meanBulkTemperatureKelvin,
        .cachedSkinTemperatureKelvin = clampedInitialSkinTemperatureKelvin,
    };
}

} // namespace derivean::engine::surfaceFlowPatch
