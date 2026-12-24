#include "column-hydrosphere/fn/EvaluatePlanetarySurfaceWindField.hpp"

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnHydrosphere {

PlanetarySurfaceWindField evaluatePlanetarySurfaceWindField(const planetColumns::PlanetColumns& columns,
                                                            double elapsedSeconds, core::WorkQueue* workQueue) {
    PlanetarySurfaceWindField field{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return field;
    }

    const std::uint32_t cellCount = columns.columnCount();
    field.windEastMetersPerSecond.assign(cellCount, 0.0f);
    field.windNorthMetersPerSecond.assign(cellCount, 0.0f);
    field.windSpeedTenMetersPerSecond.assign(cellCount, 0.0f);

    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0) ||
        !(columns.atmosphere.meanMolarMassKilogramsPerMole > 0.0)) {
        return field;
    }

    const auto& grid = *columns.grid;
    const double meanSurfaceTemperatureKelvin = std::max(
        planetColumns::computeSolidAngleWeightedMean(grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin,
                                                     columnAeolian::referenceEarthSurfaceTemperatureKelvin, workQueue),
        10.0);
    field.meanSurfaceTemperatureKelvin = meanSurfaceTemperatureKelvin;

    const auto aeolianRegime =
        columnAeolian::evaluatePlanetaryAeolianRegime(columns, elapsedSeconds, meanSurfaceTemperatureKelvin);
    const double landFrictionVelocity = aeolianRegime.characteristicWindFrictionVelocityMetersPerSecond;
    if (!(aeolianRegime.surfaceAirDensityKilogramsPerCubicMeter > 0.0) || !(landFrictionVelocity > 0.0)) {
        return field;
    }

    // Share identical planetary heat-engine dissipation rate across rough land (C_d = 2.5e-3) and smooth open ocean
    // (Large & Pond 1981 C_d_ocean(U_10)) so open-ocean winds match EvaluateOceanWindAndFetch and uniform dry land
    // recovers exact characteristicWindFrictionVelocityMetersPerSecond.
    const double referenceLandWindSpeed =
        std::min(landFrictionVelocity / std::sqrt(columnAeolian::surfaceAerodynamicDragCoefficient),
                 maximumOceanWindSpeedMetersPerSecond);
    const double referenceOceanWindSpeed = solveLargePondOpenOceanWindSpeedMetersPerSecond(landFrictionVelocity);
    field.referenceLandWindSpeedMetersPerSecond = referenceLandWindSpeed;
    field.referenceOceanWindSpeedMetersPerSecond = referenceOceanWindSpeed;

    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double area = std::max(grid.cellAreasSquareMeters[index], 0.0);
                const double waterDepthMeters = (area > 0.0 && columns.waterMassKilograms[index] > 0.0)
                                                    ? (columns.waterMassKilograms[index] / (area * waterDensity))
                                                    : 0.0;
                const double seaIceCover = index < columns.surfaceIceFraction.size()
                                               ? std::clamp(columns.surfaceIceFraction[index], 0.0, 1.0)
                                               : 0.0;
                const bool isOpenWater = waterDepthMeters > minimumOceanWaveWaterDepthMeters &&
                                         seaIceCover < packIceWindFetchBlockingFraction;
                const double localReferenceWindSpeed = isOpenWater ? referenceOceanWindSpeed : referenceLandWindSpeed;
                const core::Vector3Double windVector =
                    computeSurfaceWindVectorMetersPerSecond(grid, columns, index, localReferenceWindSpeed);
                const double windEast = core::computeDotProduct(windVector, grid.cellEastTangents[index]);
                const double windNorth = core::computeDotProduct(windVector, grid.cellNorthTangents[index]);
                const double windSpeed = core::computeVectorLength(windVector);
                field.windEastMetersPerSecond[index] = static_cast<float>(windEast);
                field.windNorthMetersPerSecond[index] = static_cast<float>(windNorth);
                field.windSpeedTenMetersPerSecond[index] = static_cast<float>(windSpeed);
            }
        });

    return field;
}

} // namespace derivean::simulation::columnHydrosphere
