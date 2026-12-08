#pragma once

#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetAtmosphereTracerCellState.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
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
