#include "planet/fn/ApplyPlanetSnapshot.hpp"
#include "gpu/fn/GpuCrustAgeEncoding.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/fn/ApplyPlanetAtmosphereSnapshot.hpp"
#include "planet/fn/ApplyPlanetAtmosphereTracerSnapshot.hpp"
#include "planet/fn/ComputeGpuPlanetDiagnostics.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::render::simulation {

namespace {

void ensurePlanetScalarVectorLength(std::vector<double>& field, std::size_t cellCount, double defaultValue = 0.0) {
    if (field.size() < cellCount) {
        field.resize(cellCount, defaultValue);
    }
}

} // namespace

bool applyPlanetSnapshotToWorldState(
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> mantleLayerSnapshot,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> atmosphereSnapshot,
    std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState> atmosphereTracerSnapshot,
    const PlanetReadbackMetadata& metadata
) {
    const std::size_t cellCount = worldState.planetGrid.totalCellCount;
    if (cellCount == 0U ||
        snapshot.size() != cellCount ||
        mantleLayerSnapshot.size() != cellCount ||
        (!atmosphereSnapshot.empty() && atmosphereSnapshot.size() != cellCount) ||
        (!atmosphereTracerSnapshot.empty() && atmosphereTracerSnapshot.size() != cellCount)) {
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
    ensurePlanetScalarVectorLength(livePlanet.solidFraction, cellCount);
    if (livePlanet.cellMaterialIdentifiers.size() < cellCount) {
        livePlanet.cellMaterialIdentifiers.resize(cellCount, livePlanet.primaryFluidMaterial);
    }
    ensurePlanetScalarVectorLength(livePlanet.cumulativeRadiatedDepthTemperature, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.outgoingLongwaveFluxWattsPerSquareMeter, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.incomingShortwaveFluxWattsPerSquareMeter, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.cumulativeAbsorbedSolarDepthTemperature, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.mantleTemperatureDeltaKelvin, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.lowerMantleTemperatureDeltaKelvin, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.broadUpperMantleDeltaKelvin, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.crustThicknessMeters, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.basalGeothermalFluxWattsPerSquareMeter, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.cumulativeRadiogenicMantleDeltaKelvin, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.cumulativeGeothermalDepthTemperature, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.chemicalCrustThicknessMeters, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.crustFelsicFraction, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.crustAgeSeconds, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.lithosphereThicknessMeters, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.crustBulkDensityKilogramsPerCubicMeter, cellCount, 3300.0);
    ensurePlanetScalarVectorLength(livePlanet.asthenosphereLog10ViscosityPascalSeconds, cellCount, 22.29);
    ensurePlanetScalarVectorLength(livePlanet.dynamicTopographyMeters, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.upperMantleDepletedMeltMassKilogramsPerSquareMeter, cellCount, -1.0);
    ensurePlanetScalarVectorLength(livePlanet.upperMantleReplenishedFertileFraction, cellCount);
    ensurePlanetScalarVectorLength(livePlanet.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter, cellCount);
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

    if (!atmosphereSnapshot.empty()) {
        applyPlanetAtmosphereSnapshotToPlanetState(livePlanet, atmosphereSnapshot, cellCount);
    }
    if (!atmosphereTracerSnapshot.empty()) {
        applyPlanetAtmosphereTracerSnapshotToPlanetState(livePlanet, atmosphereTracerSnapshot, cellCount);
    }

    worldState.lastSynchronizedPlanetClock = metadata.elapsedClock;
    worldState.lastSyncedPlanetTimeSeconds = capturedElapsedTimeSeconds;
    const AtmosphereInitialEnergyBaseline initialAtmosphereBaseline{
        worldState.initialPlanetState.initialTotalAtmosphereMassKilograms,
        worldState.initialPlanetState.initialTotalLowerAtmosphereThermalEnergyJoules,
        worldState.initialPlanetState.initialTotalUpperAtmosphereThermalEnergyJoules,
        worldState.initialPlanetState.initialTotalAtmosphereKineticEnergyJoules,
        worldState.initialPlanetState.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules,
        metadata.atmosphereDynamicsSubstepDurationSeconds,
        metadata.observedPeakAtmosphereWaveSpeedMetersPerSecond,
        worldState.initialPlanetState.initialTotalAtmosphereTracerMassKilograms,
        worldState.initialPlanetState.initialTotalAtmosphereTracerEnthalpyJoules,
    };
    worldState.latestPlanetDiagnostics = computeGpuPlanetDiagnostics(
        worldState.planetGrid, worldState.planetConfiguration,
        snapshot, mantleLayerSnapshot, atmosphereSnapshot, atmosphereTracerSnapshot,
        worldState.initialPlanetState.initialTotalFluidMassKilograms,
        worldState.initialPlanetState.initialTotalThermalEnergyJoules,
        worldState.initialPlanetState.initialTotalMantleEnergyJoules,
        initialAtmosphereBaseline, metadata.elapsedClock, metadata.completedStepCount,
        metadata.continuumStepDurationSeconds, worldState.efficiencyThreadPool.get()
    );
    livePlanet.cumulativeRadiatedEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
    livePlanet.lastInstantaneousRadiatedPowerWatts = worldState.latestPlanetDiagnostics.instantaneousRadiatedPowerWatts;
    livePlanet.cumulativeAbsorbedSolarEnergyJoules = worldState.latestPlanetDiagnostics.totalAbsorbedSolarEnergyJoules;
    livePlanet.lastInstantaneousAbsorbedSolarPowerWatts = worldState.latestPlanetDiagnostics.instantaneousAbsorbedSolarPowerWatts;
    livePlanet.cumulativeRadiogenicEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiogenicEnergyJoules;
    livePlanet.lastInstantaneousRadiogenicPowerWatts = worldState.latestPlanetDiagnostics.instantaneousRadiogenicPowerWatts;
    livePlanet.lastInstantaneousGeothermalPowerWatts = worldState.latestPlanetDiagnostics.instantaneousGeothermalPowerWatts;
    livePlanet.lastCourantFriedrichsLewyNumber = worldState.latestPlanetDiagnostics.courantFriedrichsLewyNumber;
    livePlanet.surfaceAtmosphericPressurePascals =
        worldState.latestPlanetDiagnostics.meanSurfaceAtmosphericPressurePascals;
    livePlanet.cumulativeOutgassedAtmosphereMassKilograms =
        worldState.latestPlanetDiagnostics.totalOutgassedAtmosphereMassKilograms;
    livePlanet.cumulativeOutgassedAtmosphereEnergyJoules =
        worldState.latestPlanetDiagnostics.totalOutgassedAtmosphereEnergyJoules;
    livePlanet.cumulativeOutgassedAtmosphereSurfaceGeopotentialEnergyJoules =
        worldState.latestPlanetDiagnostics.totalOutgassedAtmosphereSurfaceGeopotentialEnergyJoules;
    livePlanet.cumulativeAtmosphereSurfaceGeopotentialWorkJoules =
        worldState.latestPlanetDiagnostics.totalAtmosphereSurfaceGeopotentialWorkJoules;
    return true;
}

bool applyPlanetSnapshotToWorldState(
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> mantleLayerSnapshot,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> atmosphereSnapshot,
    const PlanetReadbackMetadata& metadata
) {
    return applyPlanetSnapshotToWorldState(
        worldState, snapshot, mantleLayerSnapshot, atmosphereSnapshot,
        std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState>{}, metadata
    );
}

bool applyPlanetSnapshotToWorldState(
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> mantleLayerSnapshot,
    const PlanetReadbackMetadata& metadata
) {
    return applyPlanetSnapshotToWorldState(
        worldState, snapshot, mantleLayerSnapshot,
        std::span<const engine::gpu::GpuPlanetAtmosphereCellState>{},
        std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState>{}, metadata
    );
}

} // namespace derivean::render::simulation
