#include "planet/fn/ApplyPlanetSnapshot.hpp"
#include "gpu/fn/GpuCrustAgeEncoding.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/fn/ComputeGpuPlanetDiagnostics.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::render::simulation {

bool applyPlanetSnapshotToWorldState(
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> mantleLayerSnapshot,
    const PlanetReadbackMetadata& metadata
) {
    const std::size_t cellCount = worldState.planetGrid.totalCellCount;
    if (cellCount == 0U ||
        snapshot.size() != cellCount ||
        mantleLayerSnapshot.size() != cellCount) {
        return false;
    }
    const double capturedElapsedTimeSeconds = derivean::simulation::time::toTotalSeconds(metadata.elapsedClock);
    auto& livePlanet = worldState.currentPlanetState;
    if (livePlanet.fluidDepthMeters.size() < cellCount ||
        livePlanet.bedrockElevationMeters.size() < cellCount ||
        livePlanet.momentumComponentX.size() < cellCount ||
        livePlanet.momentumComponentY.size() < cellCount ||
        livePlanet.momentumComponentZ.size() < cellCount ||
        livePlanet.depthTemperatureProduct.size() < cellCount ||
        livePlanet.temperatureKelvin.size() < cellCount ||
        livePlanet.depthRateMetersPerSecond.size() < cellCount ||
        livePlanet.temperatureRateKelvinPerSecond.size() < cellCount ||
        livePlanet.isostaticElevationMeters.size() < cellCount) {
        return false;
    }
    livePlanet.elapsedSimulationClock = metadata.elapsedClock;
    livePlanet.elapsedTimeSeconds = capturedElapsedTimeSeconds;
    livePlanet.completedStepCount = metadata.completedStepCount;
    if (livePlanet.solidFraction.size() < cellCount) {
        livePlanet.solidFraction.resize(cellCount, 0.0);
    }
    if (livePlanet.cellMaterialIdentifiers.size() < cellCount) {
        livePlanet.cellMaterialIdentifiers.resize(cellCount, livePlanet.primaryFluidMaterial);
    }
    if (livePlanet.cumulativeRadiatedDepthTemperature.size() < cellCount) {
        livePlanet.cumulativeRadiatedDepthTemperature.resize(cellCount, 0.0);
    }
    if (livePlanet.outgoingLongwaveFluxWattsPerSquareMeter.size() < cellCount) {
        livePlanet.outgoingLongwaveFluxWattsPerSquareMeter.resize(cellCount, 0.0);
    }
    if (livePlanet.incomingShortwaveFluxWattsPerSquareMeter.size() < cellCount) {
        livePlanet.incomingShortwaveFluxWattsPerSquareMeter.resize(cellCount, 0.0);
    }
    if (livePlanet.cumulativeAbsorbedSolarDepthTemperature.size() < cellCount) {
        livePlanet.cumulativeAbsorbedSolarDepthTemperature.resize(cellCount, 0.0);
    }
    if (livePlanet.mantleTemperatureDeltaKelvin.size() < cellCount) {
        livePlanet.mantleTemperatureDeltaKelvin.resize(cellCount, 0.0);
    }
    if (livePlanet.lowerMantleTemperatureDeltaKelvin.size() < cellCount) {
        livePlanet.lowerMantleTemperatureDeltaKelvin.resize(cellCount, 0.0);
    }
    if (livePlanet.broadUpperMantleDeltaKelvin.size() < cellCount) {
        livePlanet.broadUpperMantleDeltaKelvin.resize(cellCount, 0.0);
    }
    if (livePlanet.crustThicknessMeters.size() < cellCount) {
        livePlanet.crustThicknessMeters.resize(cellCount, 0.0);
    }
    if (livePlanet.basalGeothermalFluxWattsPerSquareMeter.size() < cellCount) {
        livePlanet.basalGeothermalFluxWattsPerSquareMeter.resize(cellCount, 0.0);
    }
    if (livePlanet.cumulativeRadiogenicMantleDeltaKelvin.size() < cellCount) {
        livePlanet.cumulativeRadiogenicMantleDeltaKelvin.resize(cellCount, 0.0);
    }
    if (livePlanet.cumulativeGeothermalDepthTemperature.size() < cellCount) {
        livePlanet.cumulativeGeothermalDepthTemperature.resize(cellCount, 0.0);
    }
    if (livePlanet.chemicalCrustThicknessMeters.size() < cellCount) {
        livePlanet.chemicalCrustThicknessMeters.resize(cellCount, 0.0);
    }
    if (livePlanet.crustFelsicFraction.size() < cellCount) {
        livePlanet.crustFelsicFraction.resize(cellCount, 0.0);
    }
    if (livePlanet.crustAgeSeconds.size() < cellCount) {
        livePlanet.crustAgeSeconds.resize(cellCount, 0.0);
    }
    if (livePlanet.lithosphereThicknessMeters.size() < cellCount) {
        livePlanet.lithosphereThicknessMeters.resize(cellCount, 0.0);
    }
    if (livePlanet.crustBulkDensityKilogramsPerCubicMeter.size() < cellCount) {
        livePlanet.crustBulkDensityKilogramsPerCubicMeter.resize(cellCount, 3300.0);
    }
    if (livePlanet.asthenosphereLog10ViscosityPascalSeconds.size() < cellCount) {
        livePlanet.asthenosphereLog10ViscosityPascalSeconds.resize(cellCount, 22.29);
    }
    if (livePlanet.dynamicTopographyMeters.size() < cellCount) {
        livePlanet.dynamicTopographyMeters.resize(cellCount, 0.0);
    }
    if (livePlanet.upperMantleDepletedMeltMassKilogramsPerSquareMeter.size() < cellCount) {
        livePlanet.upperMantleDepletedMeltMassKilogramsPerSquareMeter.resize(cellCount, -1.0);
    }
    if (livePlanet.upperMantleReplenishedFertileFraction.size() < cellCount) {
        livePlanet.upperMantleReplenishedFertileFraction.resize(cellCount, 0.0);
    }
    if (livePlanet.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter.size() < cellCount) {
        livePlanet.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter.resize(cellCount, 0.0);
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const engine::gpu::GpuPlanetCellState& gpuState = snapshot[cellIndex];
        livePlanet.fluidDepthMeters[cellIndex] = static_cast<double>(gpuState.fluidDepthMeters);
        livePlanet.bedrockElevationMeters[cellIndex] = static_cast<double>(gpuState.bedrockElevationMeters);
        livePlanet.momentumComponentX[cellIndex] = static_cast<double>(gpuState.momentumComponentX);
        livePlanet.momentumComponentY[cellIndex] = static_cast<double>(gpuState.momentumComponentY);
        livePlanet.momentumComponentZ[cellIndex] = static_cast<double>(gpuState.momentumComponentZ);
        livePlanet.depthTemperatureProduct[cellIndex] =
            static_cast<double>(gpuState.depthTemperatureProduct) +
            static_cast<double>(gpuState.depthTemperatureProductLow);
        livePlanet.temperatureKelvin[cellIndex] = static_cast<double>(gpuState.temperatureKelvin);
        livePlanet.solidFraction[cellIndex] =
            std::clamp(static_cast<double>(gpuState.solidFraction), 0.0, 1.0);
        const std::uint32_t gpuMaterialSlot = static_cast<std::uint32_t>(
            std::clamp(std::lround(static_cast<double>(gpuState.gpuMaterialIndex)), 0L, 127L)
        );
        livePlanet.cellMaterialIdentifiers[cellIndex] =
            derivean::simulation::material::decodeGpuMaterialTableIndex(gpuMaterialSlot);
        livePlanet.depthRateMetersPerSecond[cellIndex] = static_cast<double>(gpuState.depthRateMetersPerSecond);
        livePlanet.temperatureRateKelvinPerSecond[cellIndex] = static_cast<double>(gpuState.temperatureRateKelvinPerSecond);
        livePlanet.cumulativeRadiatedDepthTemperature[cellIndex] =
            static_cast<double>(gpuState.cumulativeRadiatedDepthTemperature) +
            static_cast<double>(gpuState.cumulativeRadiatedDepthTemperatureLow);
        livePlanet.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] =
            static_cast<double>(gpuState.outgoingLongwaveFluxWattsPerSquareMeter);
        livePlanet.incomingShortwaveFluxWattsPerSquareMeter[cellIndex] =
            static_cast<double>(gpuState.incomingShortwaveFluxWattsPerSquareMeter);
        livePlanet.cumulativeAbsorbedSolarDepthTemperature[cellIndex] =
            static_cast<double>(gpuState.cumulativeAbsorbedSolarDepthTemperature) +
            static_cast<double>(gpuState.cumulativeAbsorbedSolarDepthTemperatureLow);
        livePlanet.mantleTemperatureDeltaKelvin[cellIndex] =
            static_cast<double>(gpuState.mantleTemperatureDeltaHigh) +
            static_cast<double>(gpuState.mantleTemperatureDeltaLow);
        if (cellIndex < mantleLayerSnapshot.size()) {
            const auto& layer = mantleLayerSnapshot[cellIndex];
            livePlanet.lowerMantleTemperatureDeltaKelvin[cellIndex] =
                static_cast<double>(layer.lowerMantleDeltaHigh) +
                static_cast<double>(layer.lowerMantleDeltaLow);
            livePlanet.broadUpperMantleDeltaKelvin[cellIndex] =
                static_cast<double>(layer.broadUpperMantleDeltaHigh) +
                static_cast<double>(layer.broadUpperMantleDeltaLow);
            livePlanet.chemicalCrustThicknessMeters[cellIndex] =
                static_cast<double>(layer.chemicalCrustThicknessMeters);
            livePlanet.crustFelsicFraction[cellIndex] =
                static_cast<double>(layer.crustFelsicFraction);
            livePlanet.crustAgeSeconds[cellIndex] =
                engine::gpu::readGpuPlanetCrustAgeSeconds(layer);
            livePlanet.lithosphereThicknessMeters[cellIndex] =
                static_cast<double>(layer.lithosphereThicknessMeters);
            livePlanet.crustBulkDensityKilogramsPerCubicMeter[cellIndex] =
                static_cast<double>(layer.crustBulkDensityKilogramsPerCubicMeter);
            livePlanet.asthenosphereLog10ViscosityPascalSeconds[cellIndex] =
                static_cast<double>(layer.asthenosphereLog10ViscosityPascalSeconds);
            livePlanet.dynamicTopographyMeters[cellIndex] =
                static_cast<double>(layer.dynamicTopographyMeters);
            livePlanet.isostaticElevationMeters[cellIndex] =
                static_cast<double>(layer.isostaticBedrockOffsetMeters);
            if (cellIndex < livePlanet.chemicalCrustMassKilogramsPerSquareMeter.size()) {
                livePlanet.chemicalCrustMassKilogramsPerSquareMeter[cellIndex] =
                    static_cast<double>(layer.chemicalCrustMassKilogramsPerSquareMeter);
            }
            if (cellIndex < livePlanet.mantleSourceMassDeltaKilogramsPerSquareMeter.size()) {
                livePlanet.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] =
                    static_cast<double>(layer.mantleSourceMassDeltaKilogramsPerSquareMeter);
            }
            if (cellIndex < livePlanet.mantleFelsicMassDeltaKilogramsPerSquareMeter.size()) {
                livePlanet.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex] =
                    static_cast<double>(layer.mantleFelsicMassDeltaKilogramsPerSquareMeter);
            }
            livePlanet.upperMantleDepletedMeltMassKilogramsPerSquareMeter[cellIndex] =
                static_cast<double>(layer.upperMantleDepletedMeltMassHigh) +
                static_cast<double>(layer.upperMantleDepletedMeltMassLow);
            livePlanet.upperMantleReplenishedFertileFraction[cellIndex] =
                static_cast<double>(layer.upperMantleReplenishedFertileFractionHigh) +
                static_cast<double>(layer.upperMantleReplenishedFertileFractionLow);
            livePlanet.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[cellIndex] =
                static_cast<double>(layer.upperMantleReplenishedDepletedMeltMassHigh) +
                static_cast<double>(layer.upperMantleReplenishedDepletedMeltMassLow);
        }
        livePlanet.crustThicknessMeters[cellIndex] = static_cast<double>(gpuState.crustThicknessMeters);
        livePlanet.basalGeothermalFluxWattsPerSquareMeter[cellIndex] =
            static_cast<double>(gpuState.basalGeothermalFluxWattsPerSquareMeter);
        livePlanet.cumulativeRadiogenicMantleDeltaKelvin[cellIndex] =
            static_cast<double>(gpuState.cumulativeRadiogenicMantleDeltaHigh) +
            static_cast<double>(gpuState.cumulativeRadiogenicMantleDeltaLow);
        livePlanet.cumulativeGeothermalDepthTemperature[cellIndex] =
            static_cast<double>(gpuState.cumulativeGeothermalDepthTemperatureHigh) +
            static_cast<double>(gpuState.cumulativeGeothermalDepthTemperatureLow);
    }

    worldState.lastSynchronizedPlanetClock = metadata.elapsedClock;
    worldState.lastSyncedPlanetTimeSeconds = capturedElapsedTimeSeconds;
    worldState.latestPlanetDiagnostics = computeGpuPlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        snapshot,
        mantleLayerSnapshot,
        worldState.initialPlanetState.initialTotalFluidMassKilograms,
        worldState.initialPlanetState.initialTotalThermalEnergyJoules,
        worldState.initialPlanetState.initialTotalMantleEnergyJoules,
        metadata.elapsedClock,
        metadata.completedStepCount,
        metadata.continuumStepDurationSeconds,
        worldState.efficiencyThreadPool.get()
    );
    livePlanet.cumulativeRadiatedEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
    livePlanet.lastInstantaneousRadiatedPowerWatts = worldState.latestPlanetDiagnostics.instantaneousRadiatedPowerWatts;
    livePlanet.cumulativeAbsorbedSolarEnergyJoules = worldState.latestPlanetDiagnostics.totalAbsorbedSolarEnergyJoules;
    livePlanet.lastInstantaneousAbsorbedSolarPowerWatts = worldState.latestPlanetDiagnostics.instantaneousAbsorbedSolarPowerWatts;
    livePlanet.cumulativeRadiogenicEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiogenicEnergyJoules;
    livePlanet.lastInstantaneousRadiogenicPowerWatts = worldState.latestPlanetDiagnostics.instantaneousRadiogenicPowerWatts;
    livePlanet.lastInstantaneousGeothermalPowerWatts = worldState.latestPlanetDiagnostics.instantaneousGeothermalPowerWatts;
    livePlanet.lastCourantFriedrichsLewyNumber = worldState.latestPlanetDiagnostics.courantFriedrichsLewyNumber;
    return true;
}

} // namespace derivean::render::simulation
