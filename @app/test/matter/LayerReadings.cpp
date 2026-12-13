#include "LayerReadings.hpp"
#include "matter/ControlVolumes.hpp"
#include <format>
#include <stdexcept>

namespace derivean::application::test {

LayerReadings readLayers(const world::MatterView& current, const world::SectionReading& section) {
    LayerReadings readings{world::readVolume(current, {{0, 0, 0}, {1, 1, 0.25}}).value(),
                           world::readVolume(current, {{0, 0, 0.75}, {1, 1, 1}}).value()};
    // A revision number alone is local to one sequence of commits.
    if (readings.lower.fields != current->fields || readings.upper.fields != current->fields ||
        section.fields != current->fields) {
        throw std::runtime_error(
            std::format("layer or section outside committed revision {}", current->fields->revision));
    }
    for (const auto& patch : section.patches) {
        const auto contains = [&](const world::VolumeReading& reading) {
            return std::ranges::contains(reading.contributions, patch.point, &world::VolumeContribution::point);
        };
        if (contains(readings.lower) == contains(readings.upper)) {
            throw std::runtime_error("section patch must belong to exactly one layer");
        }
    }
    return readings;
}

world::MatterView changeUpperEnergy(world::MatterView current, const world::VolumeReading& upper) {
    // Use the actual contributors. A point index is valid only for the retained fields.
    if (current->fields != upper.fields) {
        throw std::runtime_error("stale upper layer");
    }
    const auto& fields = *upper.fields;
    simulation::test::ControlPoints points;
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto mixture = world::pointComponents(fields, point);
        points.push_back({fields.extents[point],
                          {mixture.begin(), mixture.end()},
                          fields.internalEnergyJoules[point],
                          fields.momentumKilogramMetersPerSecond[point]});
    }
    for (const auto& contribution : upper.contributions) {
        points.at(contribution.point).internalEnergyJoules *= 4.0 / 3.0;
    }
    if (const auto committed = simulation::commitMatter(current, points, current->layout); !committed) {
        throw std::runtime_error(committed.error());
    }
    return current;
}

void checkUnchanged(const world::MatterView& current, const world::MaterialFields& before,
                    const world::SectionReading& section) {
    const auto& after = *current->fields;
    const auto sameCorners = [](const world::MaterialVolume& first, const world::MaterialVolume& second) {
        return first.cornersMeters == second.cornersMeters;
    };
    if (section.fields != current->fields || before.revision != after.revision ||
        !std::ranges::equal(before.extents, after.extents, sameCorners) ||
        before.componentOffsets != after.componentOffsets || before.components != after.components ||
        before.internalEnergyJoules != after.internalEnergyJoules ||
        before.momentumKilogramMetersPerSecond != after.momentumKilogramMetersPerSecond ||
        world::readSection(current, section.plane).value().patches != section.patches) {
        throw std::runtime_error(
            std::format("layer reads changed material revision {} or its section", before.revision));
    }
}
} // namespace derivean::application::test
