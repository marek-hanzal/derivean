#include "gpu/fn/BuildGpuPlanetAtmosphereBuffers.hpp"

#include "gpu/fn/SplitGpuDoubleSingle.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::engine::gpu {

namespace {

double readOptionalCellScalar(const std::vector<double>& field, std::size_t cellIndex) noexcept {
    return (cellIndex < field.size()) ? field[cellIndex] : 0.0;
}

} // namespace

std::vector<GpuPlanetAtmosphereCellState> buildGpuPlanetInitialAtmosphereCellStates(
    const simulation::planet::PlanetState& planetState
) {
    const std::size_t cellCount = planetState.fluidDepthMeters.size();
    std::vector<GpuPlanetAtmosphereCellState> atmosphereStates(cellCount);

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double lowerMass = std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereLowerLayerMassKilogramsPerSquareMeter, cellIndex)
        );
        const double upperMass = std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereUpperLayerMassKilogramsPerSquareMeter, cellIndex)
        );
        const auto lowerMassSplit = splitGpuDoubleSingle(lowerMass);
        const auto upperMassSplit = splitGpuDoubleSingle(upperMass);

        const auto lowerEnthalpySplit = splitGpuDoubleSingle(
            readOptionalCellScalar(planetState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter, cellIndex)
        );
        const auto upperEnthalpySplit = splitGpuDoubleSingle(
            readOptionalCellScalar(planetState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter, cellIndex)
        );

        const auto cumulativeRadiatedSplit = splitGpuDoubleSingle(
            readOptionalCellScalar(
                planetState.atmosphereCumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeter, cellIndex
            )
        );
        const auto cumulativeAbsorbedSolarSplit = splitGpuDoubleSingle(
            readOptionalCellScalar(
                planetState.atmosphereCumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeter, cellIndex
            )
        );

        const auto cumulativeOutgassedMassSplit = splitGpuDoubleSingle(
            std::max(
                0.0, readOptionalCellScalar(planetState.atmosphereCumulativeOutgassedMassKilogramsPerSquareMeter, cellIndex)
            )
        );
        const auto cumulativeOutgassedEnthalpySplit = splitGpuDoubleSingle(
            readOptionalCellScalar(planetState.atmosphereCumulativeOutgassedEnthalpyJoulesPerSquareMeter, cellIndex)
        );
        const auto cumulativeSurfaceGeopotentialWorkSplit = splitGpuDoubleSingle(
            readOptionalCellScalar(
                planetState.atmosphereCumulativeSurfaceGeopotentialWorkJoulesPerSquareMeter, cellIndex
            )
        );
        const auto cumulativeOutgassedSurfaceGeopotentialSplit = splitGpuDoubleSingle(
            readOptionalCellScalar(
                planetState.atmosphereCumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeter, cellIndex
            )
        );

        const double pendingOutgassingMass = std::max(
            0.0, readOptionalCellScalar(planetState.atmospherePendingOutgassingMassKilogramsPerSquareMeter, cellIndex)
        );
        const double pendingOutgassingEnthalpy = std::max(
            0.0, readOptionalCellScalar(planetState.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter, cellIndex)
        );

        atmosphereStates[cellIndex] = GpuPlanetAtmosphereCellState{
            lowerMassSplit[0],
            lowerMassSplit[1],
            upperMassSplit[0],
            upperMassSplit[1],
            static_cast<float>(readOptionalCellScalar(planetState.atmosphereLowerLayerMomentumComponentX, cellIndex)),
            static_cast<float>(readOptionalCellScalar(planetState.atmosphereLowerLayerMomentumComponentY, cellIndex)),
            static_cast<float>(readOptionalCellScalar(planetState.atmosphereLowerLayerMomentumComponentZ, cellIndex)),
            static_cast<float>(readOptionalCellScalar(planetState.atmosphereLowerLayerTemperatureKelvin, cellIndex)),
            static_cast<float>(readOptionalCellScalar(planetState.atmosphereUpperLayerMomentumComponentX, cellIndex)),
            static_cast<float>(readOptionalCellScalar(planetState.atmosphereUpperLayerMomentumComponentY, cellIndex)),
            static_cast<float>(readOptionalCellScalar(planetState.atmosphereUpperLayerMomentumComponentZ, cellIndex)),
            static_cast<float>(readOptionalCellScalar(planetState.atmosphereUpperLayerTemperatureKelvin, cellIndex)),
            lowerEnthalpySplit[0],
            lowerEnthalpySplit[1],
            upperEnthalpySplit[0],
            upperEnthalpySplit[1],
            cumulativeRadiatedSplit[0],
            cumulativeRadiatedSplit[1],
            cumulativeAbsorbedSolarSplit[0],
            cumulativeAbsorbedSolarSplit[1],
            static_cast<float>(pendingOutgassingMass),
            static_cast<float>(pendingOutgassingEnthalpy),
            static_cast<float>(
                readOptionalCellScalar(planetState.atmosphereTopOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter, cellIndex)
            ),
            static_cast<float>(
                readOptionalCellScalar(planetState.atmosphereSurfaceSensibleHeatFluxWattsPerSquareMeter, cellIndex)
            ),
            cumulativeOutgassedMassSplit[0],
            cumulativeOutgassedMassSplit[1],
            cumulativeOutgassedEnthalpySplit[0],
            cumulativeOutgassedEnthalpySplit[1],
            cumulativeSurfaceGeopotentialWorkSplit[0],
            cumulativeSurfaceGeopotentialWorkSplit[1],
            cumulativeOutgassedSurfaceGeopotentialSplit[0],
            cumulativeOutgassedSurfaceGeopotentialSplit[1],
        };
    }

    return atmosphereStates;
}

std::vector<GpuPlanetAtmosphereTracerCellState> buildGpuPlanetInitialAtmosphereTracerCellStates(
    const simulation::planet::PlanetState& planetState
) {
    const std::size_t cellCount = planetState.fluidDepthMeters.size();
    std::vector<GpuPlanetAtmosphereTracerCellState> tracerStates(cellCount);

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto lowerSuspendedMassSplit = splitGpuDoubleSingle(std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter, cellIndex)
        ));
        const auto lowerSuspendedEnthalpySplit = splitGpuDoubleSingle(std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereLowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeter, cellIndex)
        ));
        const auto upperSuspendedMassSplit = splitGpuDoubleSingle(std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter, cellIndex)
        ));
        const auto upperSuspendedEnthalpySplit = splitGpuDoubleSingle(std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter, cellIndex)
        ));
        const auto lowerDepositedMassSplit = splitGpuDoubleSingle(std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereLowerLayerDepositedTracerMassKilogramsPerSquareMeter, cellIndex)
        ));
        const auto lowerDepositedEnthalpySplit = splitGpuDoubleSingle(std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereLowerLayerDepositedTracerEnthalpyJoulesPerSquareMeter, cellIndex)
        ));
        const auto upperRemovedMassSplit = splitGpuDoubleSingle(std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereUpperLayerRemovedTracerMassKilogramsPerSquareMeter, cellIndex)
        ));
        const auto upperRemovedEnthalpySplit = splitGpuDoubleSingle(std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereUpperLayerRemovedTracerEnthalpyJoulesPerSquareMeter, cellIndex)
        ));
        const float pendingLowerSourceMass = static_cast<float>(std::max(
            0.0, readOptionalCellScalar(planetState.atmospherePendingLowerLayerTracerSourceMassKilogramsPerSquareMeter, cellIndex)
        ));
        const float pendingLowerSourceEnthalpy = static_cast<float>(std::max(
            0.0, readOptionalCellScalar(planetState.atmospherePendingLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter, cellIndex)
        ));
        const float pendingUpperSourceMass = static_cast<float>(std::max(
            0.0, readOptionalCellScalar(planetState.atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter, cellIndex)
        ));
        const float pendingUpperSourceEnthalpy = static_cast<float>(std::max(
            0.0, readOptionalCellScalar(planetState.atmospherePendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter, cellIndex)
        ));
        const auto cumulativeLowerSourceMassSplit = splitGpuDoubleSingle(std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereCumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeter, cellIndex)
        ));
        const auto cumulativeUpperSourceMassSplit = splitGpuDoubleSingle(std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereCumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeter, cellIndex)
        ));
        const auto cumulativeLowerSourceEnthalpySplit = splitGpuDoubleSingle(std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereCumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter, cellIndex)
        ));
        const auto cumulativeUpperSourceEnthalpySplit = splitGpuDoubleSingle(std::max(
            0.0, readOptionalCellScalar(planetState.atmosphereCumulativeUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter, cellIndex)
        ));

        tracerStates[cellIndex] = GpuPlanetAtmosphereTracerCellState{
            lowerSuspendedMassSplit[0],
            lowerSuspendedMassSplit[1],
            lowerSuspendedEnthalpySplit[0],
            lowerSuspendedEnthalpySplit[1],
            upperSuspendedMassSplit[0],
            upperSuspendedMassSplit[1],
            upperSuspendedEnthalpySplit[0],
            upperSuspendedEnthalpySplit[1],
            lowerDepositedMassSplit[0],
            lowerDepositedMassSplit[1],
            lowerDepositedEnthalpySplit[0],
            lowerDepositedEnthalpySplit[1],
            upperRemovedMassSplit[0],
            upperRemovedMassSplit[1],
            upperRemovedEnthalpySplit[0],
            upperRemovedEnthalpySplit[1],
            pendingLowerSourceMass,
            pendingLowerSourceEnthalpy,
            pendingUpperSourceMass,
            pendingUpperSourceEnthalpy,
            cumulativeLowerSourceMassSplit[0],
            cumulativeLowerSourceMassSplit[1],
            cumulativeUpperSourceMassSplit[0],
            cumulativeUpperSourceMassSplit[1],
            cumulativeLowerSourceEnthalpySplit[0],
            cumulativeLowerSourceEnthalpySplit[1],
            cumulativeUpperSourceEnthalpySplit[0],
            cumulativeUpperSourceEnthalpySplit[1],
        };
    }

    return tracerStates;
}

} // namespace derivean::engine::gpu
