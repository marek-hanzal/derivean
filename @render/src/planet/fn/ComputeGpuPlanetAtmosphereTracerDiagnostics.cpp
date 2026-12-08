#include "planet/fn/ComputeGpuPlanetAtmosphereTracerDiagnostics.hpp"

#include "planet/atmosphere/fn/AtmosphereTracerContract.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

namespace {

struct AtmosphereTracerReductionChunk {
    double totalLowerSuspendedMassKilograms = 0.0;
    double totalUpperSuspendedMassKilograms = 0.0;
    double totalLowerDepositedMassKilograms = 0.0;
    double totalUpperRemovedMassKilograms = 0.0;
    double totalSourceMassKilograms = 0.0;
    double totalTracerEnthalpyJoules = 0.0;
    double totalSourceEnthalpyJoules = 0.0;
    double maximumOpticalDepth = 0.0;
    bool hasActiveAirborneOrPendingTracer = false;
};

double unpackDoubleSingle(float highPart, float lowPart) noexcept {
    return static_cast<double>(highPart) + static_cast<double>(lowPart);
}

} // namespace

void reduceGpuPlanetAtmosphereTracerDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState> gpuTracerStates,
    double initialTotalAtmosphereTracerMassKilograms,
    double initialTotalAtmosphereTracerEnthalpyJoules,
    engine::threading::NativeThreadPool* efficiencyThreadPool,
    derivean::simulation::planet::PlanetDiagnostics& diagnostics
) noexcept {
    const std::size_t cellCount = std::min<std::size_t>(gpuTracerStates.size(), planetGrid.totalCellCount);
    if (cellCount == 0U) {
        return;
    }

    const auto& atmosphereConfiguration = planetConfiguration.atmosphereConfiguration;
    const std::uint32_t workerCount =
        (efficiencyThreadPool != nullptr) ? std::max(1U, efficiencyThreadPool->workerCount()) : 1U;
    std::vector<AtmosphereTracerReductionChunk> chunks(workerCount);

    auto reduceRange = [&](std::uint32_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) {
        AtmosphereTracerReductionChunk local{};
        for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
            const engine::gpu::GpuPlanetAtmosphereTracerCellState& state = gpuTracerStates[cellIndex];
            const double cellArea = planetGrid.cellAreasSquareMeters[cellIndex];
            const double rawLowerSuspendedMass = unpackDoubleSingle(
                state.lowerLayerSuspendedTracerMassKilogramsPerSquareMeterHigh,
                state.lowerLayerSuspendedTracerMassKilogramsPerSquareMeterLow
            );
            const double rawUpperSuspendedMass = unpackDoubleSingle(
                state.upperLayerSuspendedTracerMassKilogramsPerSquareMeterHigh,
                state.upperLayerSuspendedTracerMassKilogramsPerSquareMeterLow
            );
            if (!(rawLowerSuspendedMass <= 0.0) ||
                !(rawUpperSuspendedMass <= 0.0) ||
                !(state.pendingLowerLayerTracerSourceMassKilogramsPerSquareMeter <= 0.0f) ||
                !(state.pendingUpperLayerTracerSourceMassKilogramsPerSquareMeter <= 0.0f)) {
                local.hasActiveAirborneOrPendingTracer = true;
            }
            const double lowerSuspendedMass = std::max(0.0, rawLowerSuspendedMass);
            const double upperSuspendedMass = std::max(0.0, rawUpperSuspendedMass);
            const double lowerDepositedMass = std::max(
                0.0,
                unpackDoubleSingle(
                    state.lowerLayerDepositedTracerMassKilogramsPerSquareMeterHigh,
                    state.lowerLayerDepositedTracerMassKilogramsPerSquareMeterLow
                )
            );
            const double upperRemovedMass = std::max(
                0.0,
                unpackDoubleSingle(
                    state.upperLayerRemovedTracerMassKilogramsPerSquareMeterHigh,
                    state.upperLayerRemovedTracerMassKilogramsPerSquareMeterLow
                )
            );
            const double lowerSourceMass = std::max(
                0.0,
                unpackDoubleSingle(
                    state.cumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeterHigh,
                    state.cumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeterLow
                )
            );
            const double upperSourceMass = std::max(
                0.0,
                unpackDoubleSingle(
                    state.cumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeterHigh,
                    state.cumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeterLow
                )
            );

            const double lowerSuspendedEnthalpy = unpackDoubleSingle(
                state.lowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeterHigh,
                state.lowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeterLow
            );
            const double upperSuspendedEnthalpy = unpackDoubleSingle(
                state.upperLayerSuspendedTracerEnthalpyJoulesPerSquareMeterHigh,
                state.upperLayerSuspendedTracerEnthalpyJoulesPerSquareMeterLow
            );
            const double lowerDepositedEnthalpy = unpackDoubleSingle(
                state.lowerLayerDepositedTracerEnthalpyJoulesPerSquareMeterHigh,
                state.lowerLayerDepositedTracerEnthalpyJoulesPerSquareMeterLow
            );
            const double upperRemovedEnthalpy = unpackDoubleSingle(
                state.upperLayerRemovedTracerEnthalpyJoulesPerSquareMeterHigh,
                state.upperLayerRemovedTracerEnthalpyJoulesPerSquareMeterLow
            );
            const double lowerSourceEnthalpy = unpackDoubleSingle(
                state.cumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeterHigh,
                state.cumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeterLow
            );
            const double upperSourceEnthalpy = unpackDoubleSingle(
                state.cumulativeUpperLayerTracerSourceEnthalpyJoulesPerSquareMeterHigh,
                state.cumulativeUpperLayerTracerSourceEnthalpyJoulesPerSquareMeterLow
            );

            local.totalLowerSuspendedMassKilograms += cellArea * lowerSuspendedMass;
            local.totalUpperSuspendedMassKilograms += cellArea * upperSuspendedMass;
            local.totalLowerDepositedMassKilograms += cellArea * lowerDepositedMass;
            local.totalUpperRemovedMassKilograms += cellArea * upperRemovedMass;
            local.totalSourceMassKilograms += cellArea * (lowerSourceMass + upperSourceMass);
            local.totalTracerEnthalpyJoules += cellArea * (
                lowerSuspendedEnthalpy + upperSuspendedEnthalpy + lowerDepositedEnthalpy + upperRemovedEnthalpy
            );
            local.totalSourceEnthalpyJoules += cellArea * (lowerSourceEnthalpy + upperSourceEnthalpy);
            const double cellOpticalDepth = derivean::simulation::planet::computeAtmosphereTracerOpticalDepth(
                atmosphereConfiguration, lowerSuspendedMass, upperSuspendedMass
            );
            local.maximumOpticalDepth = std::max(local.maximumOpticalDepth, cellOpticalDepth);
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

    AtmosphereTracerReductionChunk combined{};
    for (const AtmosphereTracerReductionChunk& chunk : chunks) {
        combined.totalLowerSuspendedMassKilograms += chunk.totalLowerSuspendedMassKilograms;
        combined.totalUpperSuspendedMassKilograms += chunk.totalUpperSuspendedMassKilograms;
        combined.totalLowerDepositedMassKilograms += chunk.totalLowerDepositedMassKilograms;
        combined.totalUpperRemovedMassKilograms += chunk.totalUpperRemovedMassKilograms;
        combined.totalSourceMassKilograms += chunk.totalSourceMassKilograms;
        combined.totalTracerEnthalpyJoules += chunk.totalTracerEnthalpyJoules;
        combined.totalSourceEnthalpyJoules += chunk.totalSourceEnthalpyJoules;
        combined.maximumOpticalDepth = std::max(combined.maximumOpticalDepth, chunk.maximumOpticalDepth);
        combined.hasActiveAirborneOrPendingTracer =
            combined.hasActiveAirborneOrPendingTracer || chunk.hasActiveAirborneOrPendingTracer;
    }

    const double totalTracerMassKilograms =
        combined.totalLowerSuspendedMassKilograms + combined.totalUpperSuspendedMassKilograms +
        combined.totalLowerDepositedMassKilograms + combined.totalUpperRemovedMassKilograms;
    diagnostics.totalLowerAtmosphereSuspendedTracerMassKilograms = combined.totalLowerSuspendedMassKilograms;
    diagnostics.totalUpperAtmosphereSuspendedTracerMassKilograms = combined.totalUpperSuspendedMassKilograms;
    diagnostics.totalLowerAtmosphereDepositedTracerMassKilograms = combined.totalLowerDepositedMassKilograms;
    diagnostics.totalUpperAtmosphereRemovedTracerMassKilograms = combined.totalUpperRemovedMassKilograms;
    diagnostics.totalAtmosphereTracerSourceMassKilograms = combined.totalSourceMassKilograms;
    diagnostics.relativeAtmosphereTracerMassDrift =
        derivean::simulation::planet::computeRelativeAtmosphereTracerBudgetDrift(
            totalTracerMassKilograms,
            initialTotalAtmosphereTracerMassKilograms,
            combined.totalSourceMassKilograms
        );
    diagnostics.totalAtmosphereTracerEnthalpyJoules = combined.totalTracerEnthalpyJoules;
    diagnostics.totalAtmosphereTracerSourceEnthalpyJoules = combined.totalSourceEnthalpyJoules;
    diagnostics.relativeAtmosphereTracerEnthalpyDrift =
        derivean::simulation::planet::computeRelativeAtmosphereTracerBudgetDrift(
            combined.totalTracerEnthalpyJoules,
            initialTotalAtmosphereTracerEnthalpyJoules,
            combined.totalSourceEnthalpyJoules
        );
    diagnostics.maximumAtmosphereTracerOpticalDepth = combined.maximumOpticalDepth;
    diagnostics.hasActiveAirborneOrPendingAtmosphereTracer = combined.hasActiveAirborneOrPendingTracer;
}

} // namespace derivean::render::simulation
