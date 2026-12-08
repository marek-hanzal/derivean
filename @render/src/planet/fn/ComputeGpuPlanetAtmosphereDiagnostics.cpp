#include "planet/fn/ComputeGpuPlanetAtmosphereDiagnostics.hpp"

#include "planet/atmosphere/fn/AtmosphereDiagnosticsClosure.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

namespace {

struct AtmosphereReductionChunk {
    double totalLowerMassKilograms = 0.0;
    double totalUpperMassKilograms = 0.0;
    double totalLowerThermalEnergyJoules = 0.0;
    double totalUpperThermalEnergyJoules = 0.0;
    double totalAtmosphereKineticEnergyJoules = 0.0;
    double totalAtmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    double totalOutgassedSurfaceGeopotentialEnergyJoules = 0.0;
    double totalSurfaceGeopotentialWorkJoules = 0.0;
    double maximumLowerWindSpeedMetersPerSecond = 0.0;
    double maximumUpperWindSpeedMetersPerSecond = 0.0;
    double maximumLowerTemperatureKelvin = 0.0;
    double maximumUpperTemperatureKelvin = 0.0;
    double totalOutgassedMassKilograms = 0.0;
    double totalOutgassedEnergyJoules = 0.0;
    double totalAtmosphereRadiatedEnergyJoules = 0.0;
    double totalAtmosphereAbsorbedSolarEnergyJoules = 0.0;
};

} // namespace

void reduceGpuPlanetAtmosphereDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetCellState> gpuCellStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> gpuAtmosphereStates,
    const AtmosphereInitialEnergyBaseline& initialAtmosphereBaseline,
    double initialTotalSurfaceThermalEnergyJoules,
    double initialTotalMantleEnergyJoules,
    engine::threading::NativeThreadPool* efficiencyThreadPool,
    derivean::simulation::planet::PlanetDiagnostics& diagnostics
) noexcept {
    const std::size_t cellCount = std::min<std::size_t>(gpuAtmosphereStates.size(), planetGrid.totalCellCount);
    const double minimumMassDivisor = std::max(
        planetConfiguration.atmosphereConfiguration.minimumRegularizationColumnMassKilogramsPerSquareMeter, 1.0e-6
    );
    const double gravity = std::max(planetConfiguration.surfaceGravityMetersPerSecondSquared, 0.0);
    AtmosphereReductionChunk combined{};

    if (cellCount > 0U) {
        const std::uint32_t workerCount =
            (efficiencyThreadPool != nullptr) ? std::max(1U, efficiencyThreadPool->workerCount()) : 1U;
        std::vector<AtmosphereReductionChunk> chunks(workerCount);

        auto reduceRange = [&](std::uint32_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) {
            AtmosphereReductionChunk local{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const engine::gpu::GpuPlanetAtmosphereCellState& state = gpuAtmosphereStates[cellIndex];
                const double cellArea = planetGrid.cellAreasSquareMeters[cellIndex];
                const double lowerMass = std::max(
                    0.0, static_cast<double>(state.lowerLayerMassKilogramsPerSquareMeterHigh) +
                             static_cast<double>(state.lowerLayerMassKilogramsPerSquareMeterLow)
                );
                const double upperMass = std::max(
                    0.0, static_cast<double>(state.upperLayerMassKilogramsPerSquareMeterHigh) +
                             static_cast<double>(state.upperLayerMassKilogramsPerSquareMeterLow)
                );
                const double lowerMomentumX = static_cast<double>(state.lowerLayerMomentumComponentX);
                const double lowerMomentumY = static_cast<double>(state.lowerLayerMomentumComponentY);
                const double lowerMomentumZ = static_cast<double>(state.lowerLayerMomentumComponentZ);
                const double upperMomentumX = static_cast<double>(state.upperLayerMomentumComponentX);
                const double upperMomentumY = static_cast<double>(state.upperLayerMomentumComponentY);
                const double upperMomentumZ = static_cast<double>(state.upperLayerMomentumComponentZ);
                const double lowerKineticEnergy =
                    derivean::simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
                        lowerMass, lowerMomentumX, lowerMomentumY, lowerMomentumZ
                    );
                const double upperKineticEnergy =
                    derivean::simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
                        upperMass, upperMomentumX, upperMomentumY, upperMomentumZ
                    );
                const double lowerWindSpeed = (lowerMass > 0.0)
                    ? (std::hypot(lowerMomentumX, lowerMomentumY, lowerMomentumZ) / std::max(lowerMass, minimumMassDivisor))
                    : 0.0;
                const double upperWindSpeed = (upperMass > 0.0)
                    ? (std::hypot(upperMomentumX, upperMomentumY, upperMomentumZ) / std::max(upperMass, minimumMassDivisor))
                    : 0.0;
                const double lowerEnthalpy = static_cast<double>(state.lowerLayerEnthalpyJoulesPerSquareMeterHigh) +
                                             static_cast<double>(state.lowerLayerEnthalpyJoulesPerSquareMeterLow);
                const double upperEnthalpy = static_cast<double>(state.upperLayerEnthalpyJoulesPerSquareMeterHigh) +
                                             static_cast<double>(state.upperLayerEnthalpyJoulesPerSquareMeterLow);
                const double outgassedMass = std::max(
                    0.0, static_cast<double>(state.cumulativeOutgassedMassKilogramsPerSquareMeterHigh) +
                             static_cast<double>(state.cumulativeOutgassedMassKilogramsPerSquareMeterLow)
                );
                const double outgassedEnergy =
                    static_cast<double>(state.cumulativeOutgassedEnthalpyJoulesPerSquareMeterHigh) +
                    static_cast<double>(state.cumulativeOutgassedEnthalpyJoulesPerSquareMeterLow);
                const double surfaceGeopotentialWork =
                    static_cast<double>(state.cumulativeSurfaceGeopotentialWorkJoulesPerSquareMeterHigh) +
                    static_cast<double>(state.cumulativeSurfaceGeopotentialWorkJoulesPerSquareMeterLow);
                const double outgassedSurfaceGeopotential =
                    static_cast<double>(state.cumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeterHigh) +
                    static_cast<double>(state.cumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeterLow);
                const double radiatedEnergy =
                    static_cast<double>(state.cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeterHigh) +
                    static_cast<double>(state.cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeterLow);
                const double absorbedSolarEnergy =
                    static_cast<double>(state.cumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeterHigh) +
                    static_cast<double>(state.cumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeterLow);
                const double surfaceElevationMeters = (cellIndex < gpuCellStates.size())
                    ? (static_cast<double>(gpuCellStates[cellIndex].bedrockElevationMeters) +
                       std::max(static_cast<double>(gpuCellStates[cellIndex].fluidDepthMeters), 0.0))
                    : 0.0;
                const double surfaceGeopotential = gravity * surfaceElevationMeters;

                local.totalLowerMassKilograms += cellArea * lowerMass;
                local.totalUpperMassKilograms += cellArea * upperMass;
                local.totalLowerThermalEnergyJoules += cellArea * lowerEnthalpy;
                local.totalUpperThermalEnergyJoules += cellArea * upperEnthalpy;
                local.totalAtmosphereKineticEnergyJoules += cellArea * (lowerKineticEnergy + upperKineticEnergy);
                local.totalAtmosphereSurfaceGeopotentialEnergyJoules += cellArea * (lowerMass + upperMass) * surfaceGeopotential;
                local.totalOutgassedSurfaceGeopotentialEnergyJoules += cellArea * outgassedSurfaceGeopotential;
                local.totalSurfaceGeopotentialWorkJoules += cellArea * surfaceGeopotentialWork;
                local.maximumLowerWindSpeedMetersPerSecond = std::max(local.maximumLowerWindSpeedMetersPerSecond, lowerWindSpeed);
                local.maximumUpperWindSpeedMetersPerSecond = std::max(local.maximumUpperWindSpeedMetersPerSecond, upperWindSpeed);
                local.maximumLowerTemperatureKelvin = std::max(local.maximumLowerTemperatureKelvin, static_cast<double>(state.lowerLayerTemperatureKelvin));
                local.maximumUpperTemperatureKelvin = std::max(local.maximumUpperTemperatureKelvin, static_cast<double>(state.upperLayerTemperatureKelvin));
                local.totalOutgassedMassKilograms += cellArea * outgassedMass;
                local.totalOutgassedEnergyJoules += cellArea * outgassedEnergy;
                local.totalAtmosphereRadiatedEnergyJoules += cellArea * radiatedEnergy;
                local.totalAtmosphereAbsorbedSolarEnergyJoules += cellArea * absorbedSolarEnergy;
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

        for (const AtmosphereReductionChunk& chunk : chunks) {
            combined.totalLowerMassKilograms += chunk.totalLowerMassKilograms;
            combined.totalUpperMassKilograms += chunk.totalUpperMassKilograms;
            combined.totalLowerThermalEnergyJoules += chunk.totalLowerThermalEnergyJoules;
            combined.totalUpperThermalEnergyJoules += chunk.totalUpperThermalEnergyJoules;
            combined.totalAtmosphereKineticEnergyJoules += chunk.totalAtmosphereKineticEnergyJoules;
            combined.totalAtmosphereSurfaceGeopotentialEnergyJoules += chunk.totalAtmosphereSurfaceGeopotentialEnergyJoules;
            combined.totalOutgassedSurfaceGeopotentialEnergyJoules += chunk.totalOutgassedSurfaceGeopotentialEnergyJoules;
            combined.totalSurfaceGeopotentialWorkJoules += chunk.totalSurfaceGeopotentialWorkJoules;
            combined.maximumLowerWindSpeedMetersPerSecond = std::max(combined.maximumLowerWindSpeedMetersPerSecond, chunk.maximumLowerWindSpeedMetersPerSecond);
            combined.maximumUpperWindSpeedMetersPerSecond = std::max(combined.maximumUpperWindSpeedMetersPerSecond, chunk.maximumUpperWindSpeedMetersPerSecond);
            combined.maximumLowerTemperatureKelvin = std::max(combined.maximumLowerTemperatureKelvin, chunk.maximumLowerTemperatureKelvin);
            combined.maximumUpperTemperatureKelvin = std::max(combined.maximumUpperTemperatureKelvin, chunk.maximumUpperTemperatureKelvin);
            combined.totalOutgassedMassKilograms += chunk.totalOutgassedMassKilograms;
            combined.totalOutgassedEnergyJoules += chunk.totalOutgassedEnergyJoules;
            combined.totalAtmosphereRadiatedEnergyJoules += chunk.totalAtmosphereRadiatedEnergyJoules;
            combined.totalAtmosphereAbsorbedSolarEnergyJoules += chunk.totalAtmosphereAbsorbedSolarEnergyJoules;
        }
    }

    const auto& atmosphereConfiguration = planetConfiguration.atmosphereConfiguration;
    const double specificHeatCapacity = atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    diagnostics.totalAtmosphereMassKilograms = combined.totalLowerMassKilograms + combined.totalUpperMassKilograms;
    diagnostics.totalOutgassedAtmosphereMassKilograms = combined.totalOutgassedMassKilograms;
    diagnostics.totalOutgassedAtmosphereEnergyJoules = combined.totalOutgassedEnergyJoules;
    diagnostics.relativeAtmosphereMassDrift = derivean::simulation::planet::computeRelativeAtmosphereMassDrift(
        diagnostics.totalAtmosphereMassKilograms,
        initialAtmosphereBaseline.initialTotalAtmosphereMassKilograms,
        combined.totalOutgassedMassKilograms
    );
    diagnostics.meanSurfaceAtmosphericPressurePascals = (planetGrid.totalSurfaceAreaSquareMeters > 0.0)
        ? ((diagnostics.totalAtmosphereMassKilograms / planetGrid.totalSurfaceAreaSquareMeters) * gravity)
        : 0.0;
    diagnostics.totalLowerAtmosphereThermalEnergyJoules = combined.totalLowerThermalEnergyJoules;
    diagnostics.totalUpperAtmosphereThermalEnergyJoules = combined.totalUpperThermalEnergyJoules;
    diagnostics.totalAtmosphereKineticEnergyJoules = combined.totalAtmosphereKineticEnergyJoules;
    diagnostics.totalAtmosphereSurfaceGeopotentialEnergyJoules = combined.totalAtmosphereSurfaceGeopotentialEnergyJoules;
    diagnostics.totalOutgassedAtmosphereSurfaceGeopotentialEnergyJoules = combined.totalOutgassedSurfaceGeopotentialEnergyJoules;
    diagnostics.totalAtmosphereSurfaceGeopotentialWorkJoules = combined.totalSurfaceGeopotentialWorkJoules;
    diagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond = combined.maximumLowerWindSpeedMetersPerSecond;
    diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond = combined.maximumUpperWindSpeedMetersPerSecond;
    diagnostics.meanLowerAtmosphereTemperatureKelvin = (combined.totalLowerMassKilograms > 0.0 && specificHeatCapacity > 0.0)
        ? (combined.totalLowerThermalEnergyJoules / (specificHeatCapacity * combined.totalLowerMassKilograms))
        : 0.0;
    diagnostics.meanUpperAtmosphereTemperatureKelvin = (combined.totalUpperMassKilograms > 0.0 && specificHeatCapacity > 0.0)
        ? (combined.totalUpperThermalEnergyJoules / (specificHeatCapacity * combined.totalUpperMassKilograms))
        : 0.0;

    const double maximumWindSpeed = std::max(
        diagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond,
        diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond
    );
    const double peakAtmosphereTemperature = std::max(combined.maximumLowerTemperatureKelvin, combined.maximumUpperTemperatureKelvin);
    const double acousticWaveSpeed = derivean::simulation::planet::computeAtmosphereAcousticWaveSpeedMetersPerSecond(
        atmosphereConfiguration, peakAtmosphereTemperature
    );
    const double effectivePeakWaveSpeed = std::max(
        maximumWindSpeed + acousticWaveSpeed,
        initialAtmosphereBaseline.observedPeakAtmosphereWaveSpeedMetersPerSecond
    );
    diagnostics.atmosphereCourantFriedrichsLewyNumber =
        (planetGrid.minimumCellWidthMeters > 0.0 && initialAtmosphereBaseline.lastAtmosphereDynamicsSubstepSeconds > 0.0)
            ? (initialAtmosphereBaseline.lastAtmosphereDynamicsSubstepSeconds * effectivePeakWaveSpeed / planetGrid.minimumCellWidthMeters)
            : 0.0;

    if (planetConfiguration.physicsToggles.enablePlanetaryAtmosphere) {
        diagnostics.totalRadiatedEnergyJoules += combined.totalAtmosphereRadiatedEnergyJoules;
        diagnostics.totalAbsorbedSolarEnergyJoules += combined.totalAtmosphereAbsorbedSolarEnergyJoules;
    }

    const auto& interiorConfiguration = planetConfiguration.interiorConfiguration;
    const derivean::simulation::planet::CoupledPlanetaryEnergyBudgetInput energyBudgetInput{
        planetConfiguration.physicsToggles.enablePlanetaryAtmosphere,
        interiorConfiguration.enableInteriorGeothermalHeat || interiorConfiguration.enableRadiogenicDecay,
        diagnostics.totalThermalEnergyJoules,
        initialTotalSurfaceThermalEnergyJoules,
        diagnostics.totalLowerAtmosphereThermalEnergyJoules,
        initialAtmosphereBaseline.initialTotalLowerAtmosphereThermalEnergyJoules,
        diagnostics.totalUpperAtmosphereThermalEnergyJoules,
        initialAtmosphereBaseline.initialTotalUpperAtmosphereThermalEnergyJoules,
        diagnostics.totalMantleEnergyDeltaJoules,
        initialTotalMantleEnergyJoules,
        diagnostics.totalRadiatedEnergyJoules,
        diagnostics.totalAbsorbedSolarEnergyJoules,
        diagnostics.totalRadiogenicEnergyJoules,
        diagnostics.totalOutgassedAtmosphereEnergyJoules,
        diagnostics.totalAtmosphereKineticEnergyJoules,
        initialAtmosphereBaseline.initialTotalAtmosphereKineticEnergyJoules,
        diagnostics.totalAtmosphereSurfaceGeopotentialEnergyJoules,
        initialAtmosphereBaseline.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules,
        diagnostics.totalOutgassedAtmosphereSurfaceGeopotentialEnergyJoules,
        diagnostics.totalAtmosphereSurfaceGeopotentialWorkJoules,
    };
    diagnostics.relativeEnergyBudgetDrift =
        derivean::simulation::planet::computeCoupledPlanetaryEnergyBudgetDrift(energyBudgetInput);
}

} // namespace derivean::render::simulation
