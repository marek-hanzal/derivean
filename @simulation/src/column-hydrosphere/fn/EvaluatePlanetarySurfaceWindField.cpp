#include "column-hydrosphere/fn/EvaluatePlanetarySurfaceWindField.hpp"

#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnHydrosphere {

PlanetarySurfaceWindField evaluatePlanetarySurfaceWindField(
    const planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    core::WorkQueue* workQueue) {
    PlanetarySurfaceWindField field{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return field;
    }

    const std::uint32_t cellCount = columns.columnCount();
    field.meanSurfaceTemperatureKelvin = surfaceWindField.meanSurfaceTemperatureKelvin;
    field.referenceLandWindSpeedMetersPerSecond = surfaceWindField.referenceLandWindSpeedMetersPerSecond;
    field.referenceOceanWindSpeedMetersPerSecond = surfaceWindField.referenceOceanWindSpeedMetersPerSecond;
    field.windEastMetersPerSecond.assign(cellCount, 0.0F);
    field.windNorthMetersPerSecond.assign(cellCount, 0.0F);
    field.windSpeedTenMetersPerSecond.assign(cellCount, 0.0F);
    if (surfaceWindField.windEastMetersPerSecond.size() != cellCount ||
        surfaceWindField.windNorthMetersPerSecond.size() != cellCount ||
        surfaceWindField.windSpeedTenMetersPerSecond.size() != cellCount) {
        return field;
    }

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                field.windEastMetersPerSecond[index] =
                    static_cast<float>(surfaceWindField.windEastMetersPerSecond[index]);
                field.windNorthMetersPerSecond[index] =
                    static_cast<float>(surfaceWindField.windNorthMetersPerSecond[index]);
                field.windSpeedTenMetersPerSecond[index] =
                    static_cast<float>(surfaceWindField.windSpeedTenMetersPerSecond[index]);
            }
        });
    return field;
}

PlanetarySurfaceWindField evaluatePlanetarySurfaceWindField(const planetColumns::PlanetColumns& columns,
                                                            double elapsedSeconds, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return PlanetarySurfaceWindField{};
    }
    const auto surfaceWindField =
        columnClimate::evaluateTwoDimensionalSurfaceWind(columns, elapsedSeconds, workQueue, false);
    return evaluatePlanetarySurfaceWindField(columns, surfaceWindField, workQueue);
}

} // namespace derivean::simulation::columnHydrosphere
