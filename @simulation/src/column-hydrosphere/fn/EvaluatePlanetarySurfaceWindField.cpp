#include "column-hydrosphere/fn/EvaluatePlanetarySurfaceWindField.hpp"

#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnHydrosphere {

PlanetarySurfaceWindField evaluatePlanetarySurfaceWindField(const planetColumns::PlanetColumns& columns,
                                                            double elapsedSeconds, core::WorkQueue* workQueue) {
    PlanetarySurfaceWindField field{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return field;
    }

    const auto twoDimensionalWind =
        columnClimate::evaluateTwoDimensionalSurfaceWind(columns, elapsedSeconds, workQueue, false);
    const std::uint32_t cellCount = columns.columnCount();
    field.meanSurfaceTemperatureKelvin = twoDimensionalWind.meanSurfaceTemperatureKelvin;
    field.referenceLandWindSpeedMetersPerSecond = twoDimensionalWind.referenceLandWindSpeedMetersPerSecond;
    field.referenceOceanWindSpeedMetersPerSecond = twoDimensionalWind.referenceOceanWindSpeedMetersPerSecond;
    field.windEastMetersPerSecond.resize(cellCount);
    field.windNorthMetersPerSecond.resize(cellCount);
    field.windSpeedTenMetersPerSecond.resize(cellCount);

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                field.windEastMetersPerSecond[index] =
                    static_cast<float>(twoDimensionalWind.windEastMetersPerSecond[index]);
                field.windNorthMetersPerSecond[index] =
                    static_cast<float>(twoDimensionalWind.windNorthMetersPerSecond[index]);
                field.windSpeedTenMetersPerSecond[index] =
                    static_cast<float>(twoDimensionalWind.windSpeedTenMetersPerSecond[index]);
            }
        });
    return field;
}

} // namespace derivean::simulation::columnHydrosphere
