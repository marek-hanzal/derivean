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

} // namespace derivean::engine::gpu
