// Cohesive parallel E-core GPU planet snapshot conservation, deep interior, Slice 4.3 3-layer, atmosphere, tracer & Slice 4.4 elevation histogram diagnostics reduction (518 lines).
#include "planet/fn/ComputeGpuPlanetDiagnostics.hpp"

#include "gpu/fn/GpuCrustAgeEncoding.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "time/type/SimulationClock.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "interior/lithosphere/fn/ComputeLithosphereProperties.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/ComputeElevationHistogram.hpp"
#include "planet/fn/ComputeGpuPlanetAtmosphereTracerDiagnostics.hpp"
#include "planet/diagnostics/type/CellMechanicalEnergy.hpp"
#include "planet/diagnostics/fn/ComputeCellMechanicalEnergy.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::render::simulation {

namespace {

// Match PlanetContinuumEdgeFlux's velocity divisor. Physical depth bounds the reconstructed wave depth.
constexpr double minimumVelocityDivisorMeters = 1.0e-3;

struct ReductionChunk {
    double totalVolumeCubicMeters = 0.0;
    double totalDepthEnthalpyArea = 0.0;
    double totalDepthTemperatureArea = 0.0;
    double totalDepthSolidFractionArea = 0.0;
    double totalRadiatedDepthTemperatureArea = 0.0;
    double totalInstantaneousRadiatedPowerWatts = 0.0;
    double totalAbsorbedSolarDepthTemperatureArea = 0.0;
    double totalInstantaneousAbsorbedSolarPowerWatts = 0.0;
    double totalMantleDeltaTemperatureArea = 0.0;
    double totalRadiogenicDeltaTemperatureArea = 0.0;
    double totalCrustThicknessArea = 0.0;
    double minimumUpperMantleDeltaKelvin = std::numeric_limits<double>::max();
    double maximumUpperMantleDeltaKelvin = std::numeric_limits<double>::lowest();
    double minimumCrustThicknessMeters = std::numeric_limits<double>::max();
    double maximumCrustThicknessMeters = 0.0;
    double totalGeothermalPowerWatts = 0.0;
    double totalKineticEnergy = 0.0;
    double totalPotentialEnergy = 0.0;
    double minimumDepthMeters = std::numeric_limits<double>::max();
    double maximumDepthMeters = 0.0;
    double minimumTemperatureKelvin = std::numeric_limits<double>::max();
    double maximumTemperatureKelvin = 0.0;
    double maximumFlowSpeedMetersPerSecond = 0.0;
    double maximumWaveSpeedMetersPerSecond = 0.0;
    double minimumBedrockMeters = std::numeric_limits<double>::max();
    double maximumBedrockMeters = std::numeric_limits<double>::lowest();
    double totalChemicalCrustArea = 0.0;
    double maximumChemicalCrustMeters = 0.0;
    double totalLithosphereArea = 0.0;
    double maximumLithosphereMeters = 0.0;
    double minimumCrustDensity = std::numeric_limits<double>::max();
    double maximumCrustDensity = std::numeric_limits<double>::lowest();
    double maximumFelsicFraction = 0.0;
    double totalCrustAgeArea = 0.0;
    double maximumCrustAgeSeconds = 0.0;
    double maximumBasalGeothermalFlux = std::numeric_limits<double>::lowest();
    double totalCrustMantleMassResidualKg = 0.0;
};

} // namespace

derivean::simulation::planet::PlanetDiagnostics computeGpuPlanetDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetCellState> gpuCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> gpuMantleLayerStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> gpuAtmosphereStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState> gpuAtmosphereTracerStates,
    double initialTotalMassKilograms,
    double initialTotalThermalEnergyJoules,
    double initialTotalMantleEnergyJoules,
    const AtmosphereInitialEnergyBaseline& initialAtmosphereBaseline,
    const derivean::simulation::time::SimulationClock& elapsedSimulationClock,
    std::uint64_t completedStepCount,
    double lastStepDeltaSeconds,
    engine::threading::NativeThreadPool* efficiencyThreadPool
) noexcept {
    derivean::simulation::planet::PlanetDiagnostics diagnostics{};
    const double elapsedTimeSeconds = derivean::simulation::time::toTotalSeconds(elapsedSimulationClock);
    diagnostics.elapsedSimulationClock = elapsedSimulationClock;
    diagnostics.elapsedTimeSeconds = elapsedTimeSeconds;
    diagnostics.completedStepCount = completedStepCount;

    const std::size_t cellCount = std::min<std::size_t>(gpuCellStates.size(), planetGrid.totalCellCount);
    if (cellCount == 0U) {
        return diagnostics;
    }

    const auto& interiorConfigForReduction = planetConfiguration.interiorConfiguration;
    const bool twoLayerMantleActive =
        derivean::simulation::interior::isTwoLayerMantleConvectionActive(interiorConfigForReduction) &&
        gpuMantleLayerStates.size() >= cellCount;
    const double upperFraction =
        derivean::simulation::interior::computeActiveUpperMantleHeatCapacityFraction(interiorConfigForReduction);
    const double lowerFraction = 1.0 - upperFraction;

    const auto thermodynamicMaterial = derivean::simulation::material::resolveThermodynamicMaterialIdentifier(
        planetConfiguration.primaryFluidMaterial
    );
    const auto materialProperties = derivean::simulation::material::getMaterialProperties(
        thermodynamicMaterial
    );
    const double density = materialProperties.referenceDensityKilogramsPerCubicMeter;
    const double specificHeat = materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const double gravity = planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const double referenceDepth = planetConfiguration.referenceFluidDepthMeters;
    const std::uint32_t workerCount =
        (efficiencyThreadPool != nullptr) ? std::max(1U, efficiencyThreadPool->workerCount()) : 1U;
    std::vector<ReductionChunk> chunks(workerCount);
    std::vector<double> surfaceElevationsMeters(cellCount, 0.0);

    auto reduceRange = [&](std::uint32_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) {
        ReductionChunk local{};
        for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
            const engine::gpu::GpuPlanetCellState& state = gpuCellStates[cellIndex];
            const double area = planetGrid.cellAreasSquareMeters[cellIndex];
            const double physicalDepthMeters = std::max(static_cast<double>(state.fluidDepthMeters), 0.0);
            const double cellBedrock = static_cast<double>(state.bedrockElevationMeters);
            surfaceElevationsMeters[cellIndex] = (cellBedrock - referenceDepth) + physicalDepthMeters;
            const double temperature = static_cast<double>(state.temperatureKelvin);
            const double momentumX = static_cast<double>(state.momentumComponentX);
            const double momentumY = static_cast<double>(state.momentumComponentY);
            const double momentumZ = static_cast<double>(state.momentumComponentZ);
            const double momentumSquared = momentumX * momentumX + momentumY * momentumY + momentumZ * momentumZ;
            const double flowSpeed = physicalDepthMeters > 0.0
                ? std::sqrt(momentumSquared) / std::max(physicalDepthMeters, minimumVelocityDivisorMeters) : 0.0;
            const double waveSpeed = flowSpeed + std::sqrt(gravity * physicalDepthMeters);

            local.totalVolumeCubicMeters += physicalDepthMeters * area;
            local.totalDepthEnthalpyArea +=
                (static_cast<double>(state.depthTemperatureProduct) + static_cast<double>(state.depthTemperatureProductLow)) * area;
            local.totalDepthTemperatureArea += physicalDepthMeters * temperature * area;
            local.totalDepthSolidFractionArea +=
                physicalDepthMeters * std::clamp(static_cast<double>(state.solidFraction), 0.0, 1.0) * area;
            local.totalRadiatedDepthTemperatureArea +=
                (static_cast<double>(state.cumulativeRadiatedDepthTemperature) +
                 static_cast<double>(state.cumulativeRadiatedDepthTemperatureLow)) * area;
            local.totalInstantaneousRadiatedPowerWatts +=
                static_cast<double>(state.outgoingLongwaveFluxWattsPerSquareMeter) * area;
            local.totalAbsorbedSolarDepthTemperatureArea +=
                (static_cast<double>(state.cumulativeAbsorbedSolarDepthTemperature) +
                 static_cast<double>(state.cumulativeAbsorbedSolarDepthTemperatureLow)) * area;
            local.totalInstantaneousAbsorbedSolarPowerWatts +=
                static_cast<double>(state.incomingShortwaveFluxWattsPerSquareMeter) * area;
            const double cellUpperMantleDelta =
                static_cast<double>(state.mantleTemperatureDeltaHigh) +
                static_cast<double>(state.mantleTemperatureDeltaLow);
            const double cellCombinedMantleDelta = twoLayerMantleActive
                ? (upperFraction * cellUpperMantleDelta +
                   lowerFraction *
                       (static_cast<double>(gpuMantleLayerStates[cellIndex].lowerMantleDeltaHigh) +
                        static_cast<double>(gpuMantleLayerStates[cellIndex].lowerMantleDeltaLow)))
                : cellUpperMantleDelta;
            local.totalMantleDeltaTemperatureArea += cellCombinedMantleDelta * area;
            local.minimumUpperMantleDeltaKelvin = std::min(local.minimumUpperMantleDeltaKelvin, cellUpperMantleDelta);
            local.maximumUpperMantleDeltaKelvin = std::max(local.maximumUpperMantleDeltaKelvin, cellUpperMantleDelta);
            local.totalRadiogenicDeltaTemperatureArea +=
                (static_cast<double>(state.cumulativeRadiogenicMantleDeltaHigh) +
                 static_cast<double>(state.cumulativeRadiogenicMantleDeltaLow)) * area;
            const double cellCrustMeters = static_cast<double>(state.crustThicknessMeters);
            local.totalCrustThicknessArea += cellCrustMeters * area;
            local.minimumCrustThicknessMeters = std::min(local.minimumCrustThicknessMeters, cellCrustMeters);
            local.maximumCrustThicknessMeters = std::max(local.maximumCrustThicknessMeters, cellCrustMeters);
            const double cellBasalGeothermalFlux = static_cast<double>(state.basalGeothermalFluxWattsPerSquareMeter);
            local.totalGeothermalPowerWatts += cellBasalGeothermalFlux * area;
            local.maximumBasalGeothermalFlux = std::max(local.maximumBasalGeothermalFlux, cellBasalGeothermalFlux);
            const derivean::simulation::planet::CellMechanicalEnergy cellMechanicalEnergy =
                derivean::simulation::planet::computeCellMechanicalEnergy(
                    area,
                    density,
                    gravity,
                    referenceDepth,
                    physicalDepthMeters,
                    cellBedrock,
                    momentumX,
                    momentumY,
                    momentumZ
                );
            local.totalKineticEnergy += cellMechanicalEnergy.kineticEnergyJoules;
            local.totalPotentialEnergy += cellMechanicalEnergy.availablePotentialEnergyJoules;
            local.minimumDepthMeters = std::min(local.minimumDepthMeters, physicalDepthMeters);
            local.maximumDepthMeters = std::max(local.maximumDepthMeters, physicalDepthMeters);
            local.minimumTemperatureKelvin = std::min(local.minimumTemperatureKelvin, temperature);
            local.maximumTemperatureKelvin = std::max(local.maximumTemperatureKelvin, temperature);
            local.maximumFlowSpeedMetersPerSecond = std::max(local.maximumFlowSpeedMetersPerSecond, flowSpeed);
            local.maximumWaveSpeedMetersPerSecond = std::max(local.maximumWaveSpeedMetersPerSecond, waveSpeed);
            local.minimumBedrockMeters = std::min(local.minimumBedrockMeters, cellBedrock);
            local.maximumBedrockMeters = std::max(local.maximumBedrockMeters, cellBedrock);
            if (cellIndex < gpuMantleLayerStates.size()) {
                const auto& layer = gpuMantleLayerStates[cellIndex];
                const double chemCrust = static_cast<double>(layer.chemicalCrustThicknessMeters);
                const double lith = static_cast<double>(layer.lithosphereThicknessMeters);
                const double felsic = static_cast<double>(layer.crustFelsicFraction);
                const double age = engine::gpu::readGpuPlanetCrustAgeSeconds(layer);
                const double crustDensity = static_cast<double>(layer.crustBulkDensityKilogramsPerCubicMeter);
                local.totalChemicalCrustArea += chemCrust * area;
                local.maximumChemicalCrustMeters = std::max(local.maximumChemicalCrustMeters, chemCrust);
                local.totalLithosphereArea += lith * area;
                local.maximumLithosphereMeters = std::max(local.maximumLithosphereMeters, lith);
                local.minimumCrustDensity = std::min(local.minimumCrustDensity, crustDensity);
                local.maximumCrustDensity = std::max(local.maximumCrustDensity, crustDensity);
                local.maximumFelsicFraction = std::max(local.maximumFelsicFraction, felsic);
                local.totalCrustAgeArea += age * area;
                local.maximumCrustAgeSeconds = std::max(local.maximumCrustAgeSeconds, age);
                local.totalCrustMantleMassResidualKg +=
                    (static_cast<double>(layer.chemicalCrustMassKilogramsPerSquareMeter) +
                     static_cast<double>(layer.mantleSourceMassDeltaKilogramsPerSquareMeter)) * area;
            }
        }
        chunks[chunkIndex] = local;
    };

    if (efficiencyThreadPool != nullptr && workerCount > 1U) {
        efficiencyThreadPool->executeParallelFor(workerCount, [&](std::uint32_t chunkIndex) {
            const std::size_t beginIndex = (cellCount * chunkIndex) / workerCount;
            const std::size_t endIndex = (cellCount * (chunkIndex + 1U)) / workerCount;
            reduceRange(chunkIndex, beginIndex, endIndex);
        });
    } else {
        reduceRange(0U, 0U, cellCount);
    }

    ReductionChunk combined{};
    for (const ReductionChunk& chunk : chunks) {
        combined.totalVolumeCubicMeters += chunk.totalVolumeCubicMeters;
        combined.totalDepthEnthalpyArea += chunk.totalDepthEnthalpyArea;
        combined.totalDepthTemperatureArea += chunk.totalDepthTemperatureArea;
        combined.totalDepthSolidFractionArea += chunk.totalDepthSolidFractionArea;
        combined.totalRadiatedDepthTemperatureArea += chunk.totalRadiatedDepthTemperatureArea;
        combined.totalInstantaneousRadiatedPowerWatts += chunk.totalInstantaneousRadiatedPowerWatts;
        combined.totalAbsorbedSolarDepthTemperatureArea += chunk.totalAbsorbedSolarDepthTemperatureArea;
        combined.totalInstantaneousAbsorbedSolarPowerWatts += chunk.totalInstantaneousAbsorbedSolarPowerWatts;
        combined.totalMantleDeltaTemperatureArea += chunk.totalMantleDeltaTemperatureArea;
        combined.totalRadiogenicDeltaTemperatureArea += chunk.totalRadiogenicDeltaTemperatureArea;
        combined.totalCrustThicknessArea += chunk.totalCrustThicknessArea;
        combined.minimumUpperMantleDeltaKelvin =
            std::min(combined.minimumUpperMantleDeltaKelvin, chunk.minimumUpperMantleDeltaKelvin);
        combined.maximumUpperMantleDeltaKelvin =
            std::max(combined.maximumUpperMantleDeltaKelvin, chunk.maximumUpperMantleDeltaKelvin);
        combined.minimumCrustThicknessMeters =
            std::min(combined.minimumCrustThicknessMeters, chunk.minimumCrustThicknessMeters);
        combined.maximumCrustThicknessMeters =
            std::max(combined.maximumCrustThicknessMeters, chunk.maximumCrustThicknessMeters);
        combined.totalGeothermalPowerWatts += chunk.totalGeothermalPowerWatts;
        combined.totalKineticEnergy += chunk.totalKineticEnergy;
        combined.totalPotentialEnergy += chunk.totalPotentialEnergy;
        combined.minimumDepthMeters = std::min(combined.minimumDepthMeters, chunk.minimumDepthMeters);
        combined.maximumDepthMeters = std::max(combined.maximumDepthMeters, chunk.maximumDepthMeters);
        combined.minimumTemperatureKelvin = std::min(combined.minimumTemperatureKelvin, chunk.minimumTemperatureKelvin);
        combined.maximumTemperatureKelvin = std::max(combined.maximumTemperatureKelvin, chunk.maximumTemperatureKelvin);
        combined.maximumFlowSpeedMetersPerSecond =
            std::max(combined.maximumFlowSpeedMetersPerSecond, chunk.maximumFlowSpeedMetersPerSecond);
        combined.maximumWaveSpeedMetersPerSecond =
            std::max(combined.maximumWaveSpeedMetersPerSecond, chunk.maximumWaveSpeedMetersPerSecond);
        combined.minimumBedrockMeters = std::min(combined.minimumBedrockMeters, chunk.minimumBedrockMeters);
        combined.maximumBedrockMeters = std::max(combined.maximumBedrockMeters, chunk.maximumBedrockMeters);
        combined.totalChemicalCrustArea += chunk.totalChemicalCrustArea;
        combined.maximumChemicalCrustMeters =
            std::max(combined.maximumChemicalCrustMeters, chunk.maximumChemicalCrustMeters);
        combined.totalLithosphereArea += chunk.totalLithosphereArea;
        combined.maximumLithosphereMeters = std::max(combined.maximumLithosphereMeters, chunk.maximumLithosphereMeters);
        combined.minimumCrustDensity = std::min(combined.minimumCrustDensity, chunk.minimumCrustDensity);
        combined.maximumCrustDensity = std::max(combined.maximumCrustDensity, chunk.maximumCrustDensity);
        combined.maximumFelsicFraction = std::max(combined.maximumFelsicFraction, chunk.maximumFelsicFraction);
        combined.totalCrustAgeArea += chunk.totalCrustAgeArea;
        combined.maximumCrustAgeSeconds = std::max(combined.maximumCrustAgeSeconds, chunk.maximumCrustAgeSeconds);
        combined.maximumBasalGeothermalFlux =
            std::max(combined.maximumBasalGeothermalFlux, chunk.maximumBasalGeothermalFlux);
        combined.totalCrustMantleMassResidualKg += chunk.totalCrustMantleMassResidualKg;
    }

    const auto& interiorConfig = planetConfiguration.interiorConfiguration;
    const double mantleArealHeatCapacity =
        derivean::simulation::interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(interiorConfig);
    const double totalMantleMassKilograms =
        planetGrid.totalSurfaceAreaSquareMeters *
        interiorConfig.mantleReferenceDensityKilogramsPerCubicMeter *
        interiorConfig.mantleEffectiveThermalThicknessMeters;
    const double currentPlanetaryAgeSeconds =
        planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds + elapsedTimeSeconds;

    diagnostics.totalFluidMassKilograms = density * combined.totalVolumeCubicMeters;
    diagnostics.totalThermalEnergyJoules = density * specificHeat * combined.totalDepthEnthalpyArea;
    diagnostics.totalRadiatedEnergyJoules = density * specificHeat * combined.totalRadiatedDepthTemperatureArea;
    diagnostics.instantaneousRadiatedPowerWatts = combined.totalInstantaneousRadiatedPowerWatts;
    diagnostics.totalAbsorbedSolarEnergyJoules = density * specificHeat * combined.totalAbsorbedSolarDepthTemperatureArea;
    diagnostics.instantaneousAbsorbedSolarPowerWatts = combined.totalInstantaneousAbsorbedSolarPowerWatts;
    diagnostics.totalMantleEnergyDeltaJoules = mantleArealHeatCapacity * combined.totalMantleDeltaTemperatureArea;
    diagnostics.totalMantleThermalEnergyJoules =
        initialTotalMantleEnergyJoules + diagnostics.totalMantleEnergyDeltaJoules;
    diagnostics.totalRadiogenicEnergyJoules = mantleArealHeatCapacity * combined.totalRadiogenicDeltaTemperatureArea;
    diagnostics.instantaneousRadiogenicPowerWatts = totalMantleMassKilograms *
        derivean::simulation::interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(
            interiorConfig, currentPlanetaryAgeSeconds
        );
    diagnostics.instantaneousGeothermalPowerWatts = combined.totalGeothermalPowerWatts;
    diagnostics.minimumUpperMantleTemperatureKelvin =
        interiorConfig.initialMantlePotentialTemperatureKelvin + combined.minimumUpperMantleDeltaKelvin;
    diagnostics.meanWholeMantleTemperatureKelvin =
        interiorConfig.initialMantlePotentialTemperatureKelvin +
        (planetGrid.totalSurfaceAreaSquareMeters > 0.0
             ? (combined.totalMantleDeltaTemperatureArea / planetGrid.totalSurfaceAreaSquareMeters)
             : 0.0);
    diagnostics.maximumUpperMantleTemperatureKelvin =
        interiorConfig.initialMantlePotentialTemperatureKelvin + combined.maximumUpperMantleDeltaKelvin;
    diagnostics.minimumCrustThicknessMeters = combined.minimumCrustThicknessMeters;
    diagnostics.meanCrustThicknessMeters =
        (planetGrid.totalSurfaceAreaSquareMeters > 0.0)
            ? (combined.totalCrustThicknessArea / planetGrid.totalSurfaceAreaSquareMeters)
            : 0.0;
    diagnostics.maximumCrustThicknessMeters = combined.maximumCrustThicknessMeters;
    diagnostics.meanBasalGeothermalFluxWattsPerSquareMeter =
        (planetGrid.totalSurfaceAreaSquareMeters > 0.0)
            ? (combined.totalGeothermalPowerWatts / planetGrid.totalSurfaceAreaSquareMeters)
            : 0.0;
    diagnostics.minimumBedrockElevationMeters = combined.minimumBedrockMeters;
    diagnostics.maximumBedrockElevationMeters = combined.maximumBedrockMeters;
    diagnostics.meanChemicalCrustThicknessMeters =
        (planetGrid.totalSurfaceAreaSquareMeters > 0.0)
            ? (combined.totalChemicalCrustArea / planetGrid.totalSurfaceAreaSquareMeters)
            : 0.0;
    diagnostics.maximumChemicalCrustThicknessMeters = combined.maximumChemicalCrustMeters;
    diagnostics.meanLithosphereThicknessMeters =
        (planetGrid.totalSurfaceAreaSquareMeters > 0.0)
            ? (combined.totalLithosphereArea / planetGrid.totalSurfaceAreaSquareMeters)
            : 0.0;
    diagnostics.maximumLithosphereThicknessMeters = combined.maximumLithosphereMeters;
    const bool hasMantleLayerSamples = !gpuMantleLayerStates.empty();
    diagnostics.minimumCrustBulkDensityKilogramsPerCubicMeter = hasMantleLayerSamples
        ? combined.minimumCrustDensity
        : interiorConfig.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter;
    diagnostics.maximumCrustBulkDensityKilogramsPerCubicMeter = hasMantleLayerSamples
        ? combined.maximumCrustDensity
        : interiorConfig.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter;
    diagnostics.maximumCrustFelsicFraction = combined.maximumFelsicFraction;
    diagnostics.meanCrustAgeSeconds =
        (planetGrid.totalSurfaceAreaSquareMeters > 0.0)
            ? (combined.totalCrustAgeArea / planetGrid.totalSurfaceAreaSquareMeters)
            : 0.0;
    diagnostics.maximumCrustAgeSeconds = combined.maximumCrustAgeSeconds;
    diagnostics.maximumBasalGeothermalFluxWattsPerSquareMeter = combined.maximumBasalGeothermalFlux;
    const double totalInitialUpperMantleSourceMassKg =
        planetGrid.totalSurfaceAreaSquareMeters *
        derivean::simulation::interior::computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(interiorConfig);
    diagnostics.relativeCrustMantleMassDrift = (totalInitialUpperMantleSourceMassKg > 0.0)
        ? (combined.totalCrustMantleMassResidualKg / totalInitialUpperMantleSourceMassKg)
        : 0.0;
    diagnostics.elevationHistogram = derivean::simulation::planet::computeAreaWeightedElevationHistogram(
        surfaceElevationsMeters,
        std::span<const double>(planetGrid.cellAreasSquareMeters.data(), cellCount)
    );
    diagnostics.totalMechanicalEnergyJoules = combined.totalKineticEnergy + combined.totalPotentialEnergy;
    if (initialTotalMassKilograms > 0.0) {
        diagnostics.relativeMassDrift =
            (diagnostics.totalFluidMassKilograms - initialTotalMassKilograms) / initialTotalMassKilograms;
    }
    if (initialTotalThermalEnergyJoules > 0.0) {
        diagnostics.relativeThermalEnergyDrift =
            (diagnostics.totalThermalEnergyJoules - initialTotalThermalEnergyJoules) / initialTotalThermalEnergyJoules;
    }
    reduceGpuPlanetAtmosphereDiagnostics(
        planetGrid,
        planetConfiguration,
        gpuCellStates,
        gpuAtmosphereStates,
        initialAtmosphereBaseline,
        initialTotalThermalEnergyJoules,
        initialTotalMantleEnergyJoules,
        efficiencyThreadPool,
        diagnostics
    );
    reduceGpuPlanetAtmosphereTracerDiagnostics(
        planetGrid,
        planetConfiguration,
        gpuAtmosphereTracerStates,
        initialAtmosphereBaseline.initialTotalAtmosphereTracerMassKilograms,
        initialAtmosphereBaseline.initialTotalAtmosphereTracerEnthalpyJoules,
        efficiencyThreadPool,
        diagnostics
    );
    const auto astronomyState = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
        planetConfiguration.astronomyConfiguration, elapsedSimulationClock
    );
    diagnostics.solarConstantWattsPerSquareMeter = astronomyState.solarConstantWattsPerSquareMeter;
    diagnostics.solarDaySeconds = astronomyState.solarDaySeconds;
    diagnostics.earthMoonDistanceMeters = astronomyState.earthMoonDistanceMeters;
    diagnostics.solarDeclinationDegrees = astronomyState.solarDeclinationRadians * (180.0 / std::numbers::pi);
    diagnostics.sunDirectionUnit = astronomyState.sunDirectionUnit;
    diagnostics.minimumDepthMeters = combined.minimumDepthMeters;
    diagnostics.maximumDepthMeters = combined.maximumDepthMeters;
    diagnostics.meanDepthMeters =
        (planetGrid.totalSurfaceAreaSquareMeters > 0.0)
            ? (combined.totalVolumeCubicMeters / planetGrid.totalSurfaceAreaSquareMeters)
            : planetConfiguration.referenceFluidDepthMeters;
    diagnostics.minimumTemperatureKelvin = combined.minimumTemperatureKelvin;
    diagnostics.maximumTemperatureKelvin = combined.maximumTemperatureKelvin;
    diagnostics.meanTemperatureKelvin =
        (combined.totalVolumeCubicMeters > 0.0)
            ? (combined.totalDepthTemperatureArea / combined.totalVolumeCubicMeters)
            : planetConfiguration.initialMeanTemperatureKelvin;
    diagnostics.meanSolidFraction =
        (combined.totalVolumeCubicMeters > 0.0)
            ? (combined.totalDepthSolidFractionArea / combined.totalVolumeCubicMeters)
            : 0.0;
    diagnostics.maximumFlowSpeedMetersPerSecond = combined.maximumFlowSpeedMetersPerSecond;
    diagnostics.courantFriedrichsLewyNumber =
        (planetGrid.minimumCellWidthMeters > 0.0)
            ? (combined.maximumWaveSpeedMetersPerSecond * lastStepDeltaSeconds / planetGrid.minimumCellWidthMeters)
            : 0.0;
    return diagnostics;
}

derivean::simulation::planet::PlanetDiagnostics computeGpuPlanetDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetCellState> gpuCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> gpuMantleLayerStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> gpuAtmosphereStates,
    double initialTotalMassKilograms,
    double initialTotalThermalEnergyJoules,
    double initialTotalMantleEnergyJoules,
    const AtmosphereInitialEnergyBaseline& initialAtmosphereBaseline,
    const derivean::simulation::time::SimulationClock& elapsedSimulationClock,
    std::uint64_t completedStepCount,
    double lastStepDeltaSeconds,
    engine::threading::NativeThreadPool* efficiencyThreadPool
) noexcept {
    return computeGpuPlanetDiagnostics(
        planetGrid,
        planetConfiguration,
        gpuCellStates,
        gpuMantleLayerStates,
        gpuAtmosphereStates,
        std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState>{},
        initialTotalMassKilograms,
        initialTotalThermalEnergyJoules,
        initialTotalMantleEnergyJoules,
        initialAtmosphereBaseline,
        elapsedSimulationClock,
        completedStepCount,
        lastStepDeltaSeconds,
        efficiencyThreadPool
    );
}

derivean::simulation::planet::PlanetDiagnostics computeGpuPlanetDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetCellState> gpuCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> gpuMantleLayerStates,
    double initialTotalMassKilograms,
    double initialTotalThermalEnergyJoules,
    double initialTotalMantleEnergyJoules,
    const derivean::simulation::time::SimulationClock& elapsedSimulationClock,
    std::uint64_t completedStepCount,
    double lastStepDeltaSeconds,
    engine::threading::NativeThreadPool* efficiencyThreadPool
) noexcept {
    return computeGpuPlanetDiagnostics(
        planetGrid,
        planetConfiguration,
        gpuCellStates,
        gpuMantleLayerStates,
        std::span<const engine::gpu::GpuPlanetAtmosphereCellState>{},
        initialTotalMassKilograms,
        initialTotalThermalEnergyJoules,
        initialTotalMantleEnergyJoules,
        AtmosphereInitialEnergyBaseline{},
        elapsedSimulationClock,
        completedStepCount,
        lastStepDeltaSeconds,
        efficiencyThreadPool
    );
}

derivean::simulation::planet::PlanetDiagnostics computeGpuPlanetDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetCellState> gpuCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> gpuMantleLayerStates,
    double initialTotalMassKilograms,
    double initialTotalThermalEnergyJoules,
    double initialTotalMantleEnergyJoules,
    double elapsedTimeSeconds,
    std::uint64_t completedStepCount,
    double lastStepDeltaSeconds,
    engine::threading::NativeThreadPool* efficiencyThreadPool
) noexcept {
    return computeGpuPlanetDiagnostics(
        planetGrid,
        planetConfiguration,
        gpuCellStates,
        gpuMantleLayerStates,
        initialTotalMassKilograms,
        initialTotalThermalEnergyJoules,
        initialTotalMantleEnergyJoules,
        derivean::simulation::time::makeSimulationClock(elapsedTimeSeconds),
        completedStepCount,
        lastStepDeltaSeconds,
        efficiencyThreadPool
    );
}

} // namespace derivean::render::simulation
