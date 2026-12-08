#include "planet/fn/ApplyPlanetAtmosphereSnapshot.hpp"

#include <algorithm>

namespace derivean::render::simulation {

namespace {

void ensureAtmosphereVectorLength(std::vector<double>& field, std::size_t cellCount) {
    if (field.size() < cellCount) {
        field.resize(cellCount, 0.0);
    }
}

} // namespace

void applyPlanetAtmosphereSnapshotToPlanetState(
    derivean::simulation::planet::PlanetState& livePlanet,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> atmosphereSnapshot,
    std::size_t cellCount
) {
    if (cellCount == 0U || atmosphereSnapshot.size() < cellCount) {
        return;
    }

    ensureAtmosphereVectorLength(livePlanet.atmosphereLowerLayerMassKilogramsPerSquareMeter, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereUpperLayerMassKilogramsPerSquareMeter, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereLowerLayerMomentumComponentX, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereLowerLayerMomentumComponentY, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereLowerLayerMomentumComponentZ, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereUpperLayerMomentumComponentX, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereUpperLayerMomentumComponentY, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereUpperLayerMomentumComponentZ, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereLowerLayerTemperatureKelvin, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereUpperLayerTemperatureKelvin, cellCount);
    ensureAtmosphereVectorLength(
        livePlanet.atmosphereCumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeter, cellCount
    );
    ensureAtmosphereVectorLength(
        livePlanet.atmosphereCumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeter, cellCount
    );
    ensureAtmosphereVectorLength(livePlanet.atmospherePendingOutgassingMassKilogramsPerSquareMeter, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter, cellCount);
    ensureAtmosphereVectorLength(
        livePlanet.atmosphereTopOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter, cellCount
    );
    ensureAtmosphereVectorLength(livePlanet.atmosphereSurfaceSensibleHeatFluxWattsPerSquareMeter, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereCumulativeOutgassedMassKilogramsPerSquareMeter, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereCumulativeOutgassedEnthalpyJoulesPerSquareMeter, cellCount);
    ensureAtmosphereVectorLength(livePlanet.atmosphereCumulativeSurfaceGeopotentialWorkJoulesPerSquareMeter, cellCount);
    ensureAtmosphereVectorLength(
        livePlanet.atmosphereCumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeter, cellCount
    );

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const engine::gpu::GpuPlanetAtmosphereCellState& state = atmosphereSnapshot[cellIndex];
        livePlanet.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] = std::max(
            0.0,
            static_cast<double>(state.lowerLayerMassKilogramsPerSquareMeterHigh) +
                static_cast<double>(state.lowerLayerMassKilogramsPerSquareMeterLow)
        );
        livePlanet.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex] = std::max(
            0.0,
            static_cast<double>(state.upperLayerMassKilogramsPerSquareMeterHigh) +
                static_cast<double>(state.upperLayerMassKilogramsPerSquareMeterLow)
        );
        livePlanet.atmosphereLowerLayerMomentumComponentX[cellIndex] =
            static_cast<double>(state.lowerLayerMomentumComponentX);
        livePlanet.atmosphereLowerLayerMomentumComponentY[cellIndex] =
            static_cast<double>(state.lowerLayerMomentumComponentY);
        livePlanet.atmosphereLowerLayerMomentumComponentZ[cellIndex] =
            static_cast<double>(state.lowerLayerMomentumComponentZ);
        livePlanet.atmosphereUpperLayerMomentumComponentX[cellIndex] =
            static_cast<double>(state.upperLayerMomentumComponentX);
        livePlanet.atmosphereUpperLayerMomentumComponentY[cellIndex] =
            static_cast<double>(state.upperLayerMomentumComponentY);
        livePlanet.atmosphereUpperLayerMomentumComponentZ[cellIndex] =
            static_cast<double>(state.upperLayerMomentumComponentZ);
        livePlanet.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] =
            static_cast<double>(state.lowerLayerEnthalpyJoulesPerSquareMeterHigh) +
            static_cast<double>(state.lowerLayerEnthalpyJoulesPerSquareMeterLow);
        livePlanet.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] =
            static_cast<double>(state.upperLayerEnthalpyJoulesPerSquareMeterHigh) +
            static_cast<double>(state.upperLayerEnthalpyJoulesPerSquareMeterLow);
        livePlanet.atmosphereLowerLayerTemperatureKelvin[cellIndex] =
            static_cast<double>(state.lowerLayerTemperatureKelvin);
        livePlanet.atmosphereUpperLayerTemperatureKelvin[cellIndex] =
            static_cast<double>(state.upperLayerTemperatureKelvin);
        livePlanet.atmosphereCumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeter[cellIndex] =
            static_cast<double>(state.cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeterHigh) +
            static_cast<double>(state.cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeterLow);
        livePlanet.atmosphereCumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeter[cellIndex] =
            static_cast<double>(state.cumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeterHigh) +
            static_cast<double>(state.cumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeterLow);
        livePlanet.atmospherePendingOutgassingMassKilogramsPerSquareMeter[cellIndex] =
            static_cast<double>(state.pendingOutgassingMassKilogramsPerSquareMeter);
        livePlanet.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter[cellIndex] =
            static_cast<double>(state.pendingOutgassingEnthalpyJoulesPerSquareMeter);
        livePlanet.atmosphereTopOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter[cellIndex] =
            static_cast<double>(state.topOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter);
        livePlanet.atmosphereSurfaceSensibleHeatFluxWattsPerSquareMeter[cellIndex] =
            static_cast<double>(state.surfaceSensibleHeatFluxWattsPerSquareMeter);
        livePlanet.atmosphereCumulativeOutgassedMassKilogramsPerSquareMeter[cellIndex] =
            static_cast<double>(state.cumulativeOutgassedMassKilogramsPerSquareMeterHigh) +
            static_cast<double>(state.cumulativeOutgassedMassKilogramsPerSquareMeterLow);
        livePlanet.atmosphereCumulativeOutgassedEnthalpyJoulesPerSquareMeter[cellIndex] =
            static_cast<double>(state.cumulativeOutgassedEnthalpyJoulesPerSquareMeterHigh) +
            static_cast<double>(state.cumulativeOutgassedEnthalpyJoulesPerSquareMeterLow);
        livePlanet.atmosphereCumulativeSurfaceGeopotentialWorkJoulesPerSquareMeter[cellIndex] =
            static_cast<double>(state.cumulativeSurfaceGeopotentialWorkJoulesPerSquareMeterHigh) +
            static_cast<double>(state.cumulativeSurfaceGeopotentialWorkJoulesPerSquareMeterLow);
        livePlanet.atmosphereCumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeter[cellIndex] =
            static_cast<double>(state.cumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeterHigh) +
            static_cast<double>(state.cumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeterLow);
    }
}

} // namespace derivean::render::simulation
