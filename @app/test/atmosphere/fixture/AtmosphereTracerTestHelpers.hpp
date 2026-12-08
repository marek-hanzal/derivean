#pragma once

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetAtmosphereTracerCellState.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <vector>

namespace derivean::application::test::atmosphere {

struct FourBufferGpuSnapshot {
    std::vector<engine::gpu::GpuPlanetCellState> cells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> mantle;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> atmosphere;
    std::vector<engine::gpu::GpuPlanetAtmosphereTracerCellState> tracer;
};

struct MixingRatioResiduals {
    double maximumLowerRatioError = 0.0;
    double maximumUpperRatioError = 0.0;
    double maximumSpecificEnthalpyError = 0.0;
    double minimumAirMassRatio = 1.0e9;
    double maximumAirMassRatio = 0.0;
    bool allFiniteNonNegative = true;
};

template <typename Element>
inline bool buffersBitIdentical(const std::vector<Element>& first, const std::vector<Element>& second) noexcept {
    return !first.empty() && first.size() == second.size() &&
           std::memcmp(first.data(), second.data(), first.size() * sizeof(Element)) == 0;
}

inline bool downloadAllFourPlanetBuffers(
    const render::simulation::GpuSimulationEngine& simulationEngine,
    FourBufferGpuSnapshot& outputSnapshot
) {
    return simulationEngine.downloadActivePlanetAndMantleStates(outputSnapshot.cells, outputSnapshot.mantle) &&
           simulationEngine.downloadActivePlanetAtmosphereStates(outputSnapshot.atmosphere) &&
           simulationEngine.downloadActivePlanetAtmosphereTracerStates(outputSnapshot.tracer);
}

inline bool snapshotsBitIdentical(const FourBufferGpuSnapshot& first, const FourBufferGpuSnapshot& second) noexcept {
    return buffersBitIdentical(first.cells, second.cells) &&
           buffersBitIdentical(first.mantle, second.mantle) &&
           buffersBitIdentical(first.atmosphere, second.atmosphere) &&
           buffersBitIdentical(first.tracer, second.tracer);
}

inline void seedLocalizedEruptionPlume(engine::world::SimulationWorldState& worldState) noexcept {
    const auto& grid = worldState.planetGrid;
    auto& initialState = worldState.initialPlanetState;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        if (direction.coordinateX > 0.985) {
            const double weight = (direction.coordinateX - 0.985) / 0.015;
            initialState.atmospherePendingLowerLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] = 3.0 * weight;
            initialState.atmospherePendingLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter[cellIndex] =
                3.0 * weight * 8.0e5;
            initialState.atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] = 0.04 * weight;
            initialState.atmospherePendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter[cellIndex] =
                0.04 * weight * 6.0e5;
        }
    }
    worldState.currentPlanetState = initialState;
}

inline void seedZonalWindAndSuspendedUpperPlume(
    engine::world::SimulationWorldState& worldState,
    double eastwardZonalSpeedMetersPerSecond,
    bool seedAirborneUpperPlume
) noexcept {
    const auto& grid = worldState.planetGrid;
    auto& initialState = worldState.initialPlanetState;
    constexpr double plumeSpecificEnthalpyJoulesPerKilogram = 600000.0;
    double totalInitialTracerMassKilograms = 0.0;
    double totalInitialTracerEnthalpyJoules = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const auto& eastTangent = grid.cellEastTangents[cellIndex];
        const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - direction.coordinateY * direction.coordinateY));
        const double zonalSpeed = eastwardZonalSpeedMetersPerSecond * cosineLatitude;
        const double lowerAirMass = initialState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperAirMass = initialState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        initialState.atmosphereLowerLayerMomentumComponentX[cellIndex] = lowerAirMass * zonalSpeed * eastTangent.coordinateX;
        initialState.atmosphereLowerLayerMomentumComponentY[cellIndex] = lowerAirMass * zonalSpeed * eastTangent.coordinateY;
        initialState.atmosphereLowerLayerMomentumComponentZ[cellIndex] = lowerAirMass * zonalSpeed * eastTangent.coordinateZ;
        initialState.atmosphereUpperLayerMomentumComponentX[cellIndex] = upperAirMass * zonalSpeed * eastTangent.coordinateX;
        initialState.atmosphereUpperLayerMomentumComponentY[cellIndex] = upperAirMass * zonalSpeed * eastTangent.coordinateY;
        initialState.atmosphereUpperLayerMomentumComponentZ[cellIndex] = upperAirMass * zonalSpeed * eastTangent.coordinateZ;

        if (seedAirborneUpperPlume && direction.coordinateX > 0.985) {
            const double plumeMass = 0.01 * ((direction.coordinateX - 0.985) / 0.015);
            const double plumeEnthalpy = plumeMass * plumeSpecificEnthalpyJoulesPerKilogram;
            initialState.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex] = plumeMass;
            initialState.atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[cellIndex] = plumeEnthalpy;
            totalInitialTracerMassKilograms += grid.cellAreasSquareMeters[cellIndex] * plumeMass;
            totalInitialTracerEnthalpyJoules += grid.cellAreasSquareMeters[cellIndex] * plumeEnthalpy;
        }
    }

    initialState.initialTotalAtmosphereTracerMassKilograms = totalInitialTracerMassKilograms;
    initialState.initialTotalAtmosphereTracerEnthalpyJoules = totalInitialTracerEnthalpyJoules;
    const auto baselineDiagnostics =
        simulation::planet::computePlanetDiagnostics(grid, worldState.planetConfiguration, initialState);
    initialState.initialTotalAtmosphereMassKilograms = baselineDiagnostics.totalAtmosphereMassKilograms;
    initialState.initialTotalLowerAtmosphereThermalEnergyJoules = baselineDiagnostics.totalLowerAtmosphereThermalEnergyJoules;
    initialState.initialTotalUpperAtmosphereThermalEnergyJoules = baselineDiagnostics.totalUpperAtmosphereThermalEnergyJoules;
    initialState.initialTotalAtmosphereKineticEnergyJoules = baselineDiagnostics.totalAtmosphereKineticEnergyJoules;
    initialState.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules =
        baselineDiagnostics.totalAtmosphereSurfaceGeopotentialEnergyJoules;
    worldState.currentPlanetState = initialState;
    worldState.latestPlanetDiagnostics = baselineDiagnostics;
}

inline double computeUpperPlumeEastwardCentroidRadians(const engine::world::SimulationWorldState& worldState) noexcept {
    const auto& grid = worldState.planetGrid;
    const auto& state = worldState.currentPlanetState;
    double weightedSum = 0.0;
    double massSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double upperMass = state.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex];
        if (upperMass <= 0.0) {
            continue;
        }
        const auto& direction = grid.cellDirections[cellIndex];
        const double cellMass = grid.cellAreasSquareMeters[cellIndex] * upperMass;
        weightedSum += cellMass * std::atan2(-direction.coordinateZ, direction.coordinateX);
        massSum += cellMass;
    }
    return weightedSum / std::max(massSum, 1.0);
}

inline engine::world::SimulationWorldState createReviewerMacroGuardWorld(
    bool seedAirborneUpperPlume,
    bool enableAtmosphericDynamics,
    double removalTimescaleSeconds
) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 38591ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = 300.0;
    options.referenceFluidDepthMeters = 25.0;
    auto& atmosphereConfiguration = options.atmosphereConfiguration;
    atmosphereConfiguration.enableAtmosphericDynamics = enableAtmosphericDynamics;
    atmosphereConfiguration.enableAtmosphericTracerTransport = true;
    atmosphereConfiguration.enableVerticalTracerExchange = false;
    atmosphereConfiguration.enableDryConvectiveAdjustment = false;
    atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 300.0;
    atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 300.0;
    atmosphereConfiguration.surfaceMomentumDragCoefficient = 0.0;
    atmosphereConfiguration.orographicDragCoefficient = 0.0;
    atmosphereConfiguration.upperLayerRayleighDampingTimescaleSeconds = 0.0;
    atmosphereConfiguration.verticalMassExchangeTimescaleSeconds = 0.0;
    atmosphereConfiguration.verticalMomentumMixingTimescaleSeconds = 0.0;
    atmosphereConfiguration.lowerLayerTracerSedimentationTimescaleSeconds = removalTimescaleSeconds;
    atmosphereConfiguration.upperLayerTracerRemovalTimescaleSeconds = removalTimescaleSeconds;
    atmosphereConfiguration.lowerLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram = 0.0;
    atmosphereConfiguration.upperLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram = 0.0;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    worldState.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    seedZonalWindAndSuspendedUpperPlume(worldState, 60.0, seedAirborneUpperPlume);
    return worldState;
}

inline MixingRatioResiduals measureMixingRatioResiduals(
    const engine::world::SimulationWorldState& worldState,
    double expectedLowerRatio,
    double expectedUpperRatio,
    double expectedSpecificEnthalpy,
    double referenceAirMassPerLayer,
    double minimumAirMassThreshold
) noexcept {
    MixingRatioResiduals residuals{};
    const auto& state = worldState.currentPlanetState;
    const std::uint32_t cellCount = worldState.planetGrid.totalCellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double lowerAir = state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperAir = state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double lowerTracer = state.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex];
        const double upperTracer = state.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex];
        const double lowerEnthalpy =
            state.atmosphereLowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[cellIndex];
        const double upperEnthalpy =
            state.atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[cellIndex];

        if (!std::isfinite(lowerTracer) || !std::isfinite(upperTracer) ||
            !std::isfinite(lowerEnthalpy) || !std::isfinite(upperEnthalpy) ||
            lowerTracer < 0.0 || upperTracer < 0.0 || lowerEnthalpy < 0.0 || upperEnthalpy < 0.0) {
            residuals.allFiniteNonNegative = false;
            return residuals;
        }
        if (lowerAir >= minimumAirMassThreshold) {
            const double lowerRatio = lowerTracer / lowerAir;
            residuals.maximumLowerRatioError = std::max(
                residuals.maximumLowerRatioError,
                std::abs(lowerRatio - expectedLowerRatio) / std::max(expectedLowerRatio, 1.0e-12)
            );
            residuals.minimumAirMassRatio = std::min(residuals.minimumAirMassRatio, lowerAir / referenceAirMassPerLayer);
            residuals.maximumAirMassRatio = std::max(residuals.maximumAirMassRatio, lowerAir / referenceAirMassPerLayer);
            if (lowerTracer > 1.0e-9) {
                residuals.maximumSpecificEnthalpyError = std::max(
                    residuals.maximumSpecificEnthalpyError,
                    std::abs((lowerEnthalpy / lowerTracer) - expectedSpecificEnthalpy) / expectedSpecificEnthalpy
                );
            }
        }
        if (upperAir >= minimumAirMassThreshold) {
            const double upperRatio = upperTracer / upperAir;
            residuals.maximumUpperRatioError = std::max(
                residuals.maximumUpperRatioError,
                std::abs(upperRatio - expectedUpperRatio) / std::max(expectedUpperRatio, 1.0e-12)
            );
            if (upperTracer > 1.0e-9) {
                residuals.maximumSpecificEnthalpyError = std::max(
                    residuals.maximumSpecificEnthalpyError,
                    std::abs((upperEnthalpy / upperTracer) - expectedSpecificEnthalpy) / expectedSpecificEnthalpy
                );
            }
        }
    }
    return residuals;
}

} // namespace derivean::application::test::atmosphere
