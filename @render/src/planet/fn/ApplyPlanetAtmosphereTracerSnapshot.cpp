#include "planet/fn/ApplyPlanetAtmosphereTracerSnapshot.hpp"

#include <algorithm>

namespace derivean::render::simulation {

namespace {

void ensureTracerVectorLength(std::vector<double>& field, std::size_t cellCount) {
    if (field.size() < cellCount) {
        field.resize(cellCount, 0.0);
    }
}

double unpackDoubleSingleScalar(float highPart, float lowPart) noexcept {
    return static_cast<double>(highPart) + static_cast<double>(lowPart);
}

} // namespace

void applyPlanetAtmosphereTracerSnapshotToPlanetState(
    derivean::simulation::planet::PlanetState& livePlanet,
    std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState> tracerSnapshot,
    std::size_t cellCount
) {
    if (cellCount == 0U || tracerSnapshot.size() < cellCount) {
        return;
    }

    ensureTracerVectorLength(livePlanet.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter, cellCount);
    ensureTracerVectorLength(livePlanet.atmosphereLowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeter, cellCount);
    ensureTracerVectorLength(livePlanet.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter, cellCount);
    ensureTracerVectorLength(livePlanet.atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter, cellCount);
    ensureTracerVectorLength(livePlanet.atmosphereLowerLayerDepositedTracerMassKilogramsPerSquareMeter, cellCount);
    ensureTracerVectorLength(livePlanet.atmosphereLowerLayerDepositedTracerEnthalpyJoulesPerSquareMeter, cellCount);
    ensureTracerVectorLength(livePlanet.atmosphereUpperLayerRemovedTracerMassKilogramsPerSquareMeter, cellCount);
    ensureTracerVectorLength(livePlanet.atmosphereUpperLayerRemovedTracerEnthalpyJoulesPerSquareMeter, cellCount);
    ensureTracerVectorLength(livePlanet.atmospherePendingLowerLayerTracerSourceMassKilogramsPerSquareMeter, cellCount);
    ensureTracerVectorLength(livePlanet.atmospherePendingLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter, cellCount);
    ensureTracerVectorLength(livePlanet.atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter, cellCount);
    ensureTracerVectorLength(livePlanet.atmospherePendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter, cellCount);
    ensureTracerVectorLength(
        livePlanet.atmosphereCumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeter, cellCount
    );
    ensureTracerVectorLength(
        livePlanet.atmosphereCumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeter, cellCount
    );
    ensureTracerVectorLength(
        livePlanet.atmosphereCumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter, cellCount
    );
    ensureTracerVectorLength(
        livePlanet.atmosphereCumulativeUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter, cellCount
    );

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const engine::gpu::GpuPlanetAtmosphereTracerCellState& state = tracerSnapshot[cellIndex];
        livePlanet.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex] = std::max(
            0.0,
            unpackDoubleSingleScalar(
                state.lowerLayerSuspendedTracerMassKilogramsPerSquareMeterHigh,
                state.lowerLayerSuspendedTracerMassKilogramsPerSquareMeterLow
            )
        );
        livePlanet.atmosphereLowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[cellIndex] =
            unpackDoubleSingleScalar(
                state.lowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeterHigh,
                state.lowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeterLow
            );
        livePlanet.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex] = std::max(
            0.0,
            unpackDoubleSingleScalar(
                state.upperLayerSuspendedTracerMassKilogramsPerSquareMeterHigh,
                state.upperLayerSuspendedTracerMassKilogramsPerSquareMeterLow
            )
        );
        livePlanet.atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[cellIndex] =
            unpackDoubleSingleScalar(
                state.upperLayerSuspendedTracerEnthalpyJoulesPerSquareMeterHigh,
                state.upperLayerSuspendedTracerEnthalpyJoulesPerSquareMeterLow
            );
        livePlanet.atmosphereLowerLayerDepositedTracerMassKilogramsPerSquareMeter[cellIndex] = std::max(
            0.0,
            unpackDoubleSingleScalar(
                state.lowerLayerDepositedTracerMassKilogramsPerSquareMeterHigh,
                state.lowerLayerDepositedTracerMassKilogramsPerSquareMeterLow
            )
        );
        livePlanet.atmosphereLowerLayerDepositedTracerEnthalpyJoulesPerSquareMeter[cellIndex] =
            unpackDoubleSingleScalar(
                state.lowerLayerDepositedTracerEnthalpyJoulesPerSquareMeterHigh,
                state.lowerLayerDepositedTracerEnthalpyJoulesPerSquareMeterLow
            );
        livePlanet.atmosphereUpperLayerRemovedTracerMassKilogramsPerSquareMeter[cellIndex] = std::max(
            0.0,
            unpackDoubleSingleScalar(
                state.upperLayerRemovedTracerMassKilogramsPerSquareMeterHigh,
                state.upperLayerRemovedTracerMassKilogramsPerSquareMeterLow
            )
        );
        livePlanet.atmosphereUpperLayerRemovedTracerEnthalpyJoulesPerSquareMeter[cellIndex] =
            unpackDoubleSingleScalar(
                state.upperLayerRemovedTracerEnthalpyJoulesPerSquareMeterHigh,
                state.upperLayerRemovedTracerEnthalpyJoulesPerSquareMeterLow
            );
        livePlanet.atmospherePendingLowerLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] =
            static_cast<double>(state.pendingLowerLayerTracerSourceMassKilogramsPerSquareMeter);
        livePlanet.atmospherePendingLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter[cellIndex] =
            static_cast<double>(state.pendingLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter);
        livePlanet.atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] =
            static_cast<double>(state.pendingUpperLayerTracerSourceMassKilogramsPerSquareMeter);
        livePlanet.atmospherePendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter[cellIndex] =
            static_cast<double>(state.pendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter);
        livePlanet.atmosphereCumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] = std::max(
            0.0,
            unpackDoubleSingleScalar(
                state.cumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeterHigh,
                state.cumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeterLow
            )
        );
        livePlanet.atmosphereCumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] = std::max(
            0.0,
            unpackDoubleSingleScalar(
                state.cumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeterHigh,
                state.cumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeterLow
            )
        );
        livePlanet.atmosphereCumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter[cellIndex] =
            unpackDoubleSingleScalar(
                state.cumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeterHigh,
                state.cumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeterLow
            );
        livePlanet.atmosphereCumulativeUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter[cellIndex] =
            unpackDoubleSingleScalar(
                state.cumulativeUpperLayerTracerSourceEnthalpyJoulesPerSquareMeterHigh,
                state.cumulativeUpperLayerTracerSourceEnthalpyJoulesPerSquareMeterLow
            );
    }
}

} // namespace derivean::render::simulation
