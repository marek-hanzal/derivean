#include "planet-view/fn/Neighborhoods.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-view/fn/PointValues.hpp"
#include "spatial-thermal/fn/ReadThermalVolume.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>

namespace derivean::engine::planetView {
namespace {
std::expected<NeighborhoodReading, std::string> readNeighborhood(const Source& source,
                                                                 world::Vector3Double positionMeters,
                                                                 double halfWidthMeters) {
    if (!std::isfinite(halfWidthMeters) || halfWidthMeters <= 0) {
        return std::unexpected("planet neighborhood requires a finite positive half width in meters");
    }
    const world::Vector3Double halfWidths{halfWidthMeters, halfWidthMeters, halfWidthMeters};
    const world::SpaceBox box{world::subtractVectors(positionMeters, halfWidths),
                              world::addVectors(positionMeters, halfWidths)};
    NeighborhoodReading result{};
    result.halfWidthMeters = halfWidthMeters;
    if (!source.hasCurrentMaterial()) {
        auto volume = world::readAnalyticVolume(source.matter, box);
        if (!volume) {
            return std::unexpected(std::move(volume.error()));
        }
        result.volume = std::move(*volume);
        return result;
    }

    // Source has already bound the S04 column to these exact S01 fields.
    auto thermal =
        simulation::spatialThermal::readThermalVolume(source.matter, box, {source.matter->fields, source.material});
    if (!thermal) {
        return std::unexpected(std::move(thermal.error()));
    }
    result.volume = std::move(thermal->matter);
    result.massWeightedTemperatureKelvin = thermal->massWeightedTemperatureKelvin;
    result.occupiedVolumeWeightedPressurePascals = thermal->volumeWeightedPressurePascals;
    result.liquidComponents = std::move(thermal->liquidComponents);
    if (!result.volume.contributions.empty()) {
        result.liquidMassKilograms = world::componentMassKilograms(result.liquidComponents);
        result.liquidMassPercent = 100 * (*result.liquidMassKilograms / world::totalMassKilograms(result.volume));
    }
    return result;
}
} // namespace

std::expected<std::vector<NeighborhoodReading>, std::string> readNeighborhoods(
    const Source& source, world::Vector3Double positionMeters, std::span<const double> halfWidthsMeters) {
    if (auto valid = validateSource(source); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    std::vector<NeighborhoodReading> result;
    result.reserve(halfWidthsMeters.size());
    for (const double halfWidth : halfWidthsMeters) {
        auto neighborhood = readNeighborhood(source, positionMeters, halfWidth);
        if (!neighborhood) {
            return std::unexpected(std::move(neighborhood.error()));
        }
        result.push_back(std::move(*neighborhood));
    }
    return result;
}
} // namespace derivean::engine::planetView
