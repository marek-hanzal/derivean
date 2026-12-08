#include "planet/fn/ComputeGpuPlanetAtmosphereDiagnostics.hpp"

#include "planet/atmosphere/fn/AtmosphereDiagnosticsClosure.hpp"

#include <algorithm>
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
    double totalOutgassedMassKilograms = 0.0;
    double totalOutgassedEnergyJoules = 0.0;
    double totalAtmosphereRadiatedEnergyJoules = 0.0;
    double totalAtmosphereAbsorbedSolarEnergyJoules = 0.0;
};

} // namespace

void reduceGpuPlanetAtmosphereDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> gpuAtmosphereStates,
    const AtmosphereInitialEnergyBaseline& initialAtmosphereBaseline,
    double initialTotalSurfaceThermalEnergyJoules,
    double initialTotalMantleEnergyJoules,
    engine::threading::NativeThreadPool* efficiencyThreadPool,
    derivean::simulation::planet::PlanetDiagnostics& diagnostics
) noexcept {
    const std::size_t cellCount = std::min<std::size_t>(gpuAtmosphereStates.size(), planetGrid.totalCellCount);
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
                    0.0,
                    static_cast<double>(state.lowerLayerMassKilogramsPerSquareMeterHigh) +
                        static_cast<double>(state.lowerLayerMassKilogramsPerSquareMeterLow)
                );
                const double upperMass = std::max(
                    0.0,
                    static_cast<double>(state.upperLayerMassKilogramsPerSquareMeterHigh) +
                        static_cast<double>(state.upperLayerMassKilogramsPerSquareMeterLow)
                );
                const double lowerEnthalpy =
                    static_cast<double>(state.lowerLayerEnthalpyJoulesPerSquareMeterHigh) +
                    static_cast<double>(state.lowerLayerEnthalpyJoulesPerSquareMeterLow);
                const double upperEnthalpy =
                    static_cast<double>(state.upperLayerEnthalpyJoulesPerSquareMeterHigh) +
                    static_cast<double>(state.upperLayerEnthalpyJoulesPerSquareMeterLow);
                const double outgassedMass = std::max(
                    0.0,
                    static_cast<double>(state.cumulativeOutgassedMassKilogramsPerSquareMeterHigh) +
                        static_cast<double>(state.cumulativeOutgassedMassKilogramsPerSquareMeterLow)
                );
                const double outgassedEnergy =
                    static_cast<double>(state.cumulativeOutgassedEnthalpyJoulesPerSquareMeterHigh) +
                    static_cast<double>(state.cumulativeOutgassedEnthalpyJoulesPerSquareMeterLow);
                const double radiatedEnergy =
                    static_cast<double>(state.cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeterHigh) +
                    static_cast<double>(state.cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeterLow);
                const double absorbedSolarEnergy =
                    static_cast<double>(state.cumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeterHigh) +
                    static_cast<double>(state.cumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeterLow);

                local.totalLowerMassKilograms += cellArea * lowerMass;
                local.totalUpperMassKilograms += cellArea * upperMass;
                local.totalLowerThermalEnergyJoules += cellArea * lowerEnthalpy;
                local.totalUpperThermalEnergyJoules += cellArea * upperEnthalpy;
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
            combined.totalOutgassedMassKilograms += chunk.totalOutgassedMassKilograms;
            combined.totalOutgassedEnergyJoules += chunk.totalOutgassedEnergyJoules;
            combined.totalAtmosphereRadiatedEnergyJoules += chunk.totalAtmosphereRadiatedEnergyJoules;
            combined.totalAtmosphereAbsorbedSolarEnergyJoules += chunk.totalAtmosphereAbsorbedSolarEnergyJoules;
        }
    }

    const double specificHeatCapacity =
        planetConfiguration.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    diagnostics.totalAtmosphereMassKilograms = combined.totalLowerMassKilograms + combined.totalUpperMassKilograms;
    diagnostics.totalOutgassedAtmosphereMassKilograms = combined.totalOutgassedMassKilograms;
    diagnostics.totalOutgassedAtmosphereEnergyJoules = combined.totalOutgassedEnergyJoules;
    diagnostics.relativeAtmosphereMassDrift = derivean::simulation::planet::computeRelativeAtmosphereMassDrift(
        diagnostics.totalAtmosphereMassKilograms,
        initialAtmosphereBaseline.initialTotalAtmosphereMassKilograms,
        combined.totalOutgassedMassKilograms
    );
    diagnostics.meanSurfaceAtmosphericPressurePascals =
        (planetGrid.totalSurfaceAreaSquareMeters > 0.0)
            ? ((diagnostics.totalAtmosphereMassKilograms / planetGrid.totalSurfaceAreaSquareMeters) *
               planetConfiguration.surfaceGravityMetersPerSecondSquared)
            : 0.0;
    diagnostics.totalLowerAtmosphereThermalEnergyJoules = combined.totalLowerThermalEnergyJoules;
    diagnostics.totalUpperAtmosphereThermalEnergyJoules = combined.totalUpperThermalEnergyJoules;
    diagnostics.meanLowerAtmosphereTemperatureKelvin =
        (combined.totalLowerMassKilograms > 0.0 && specificHeatCapacity > 0.0)
            ? (combined.totalLowerThermalEnergyJoules / (specificHeatCapacity * combined.totalLowerMassKilograms))
            : 0.0;
    diagnostics.meanUpperAtmosphereTemperatureKelvin =
        (combined.totalUpperMassKilograms > 0.0 && specificHeatCapacity > 0.0)
            ? (combined.totalUpperThermalEnergyJoules / (specificHeatCapacity * combined.totalUpperMassKilograms))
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
    };
    diagnostics.relativeEnergyBudgetDrift =
        derivean::simulation::planet::computeCoupledPlanetaryEnergyBudgetDrift(energyBudgetInput);
}

} // namespace derivean::render::simulation
