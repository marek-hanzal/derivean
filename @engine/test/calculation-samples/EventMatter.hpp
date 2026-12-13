#pragma once
#include "matter/ControlVolumes.hpp"
#include <stdexcept>

namespace derivean::engine::test {
inline constexpr std::array eventLayers{world::SpaceBox{{0, 0, 0}, {1, 1, 0.25}},
                                        world::SpaceBox{{0, 0, 0.75}, {1, 1, 1}}};

// Keep S01's two separated 750 kg layers and opposite momenta. Only their internal energies differ.
[[nodiscard]] inline world::MatterView eventMatter() {
    auto points = simulation::test::separatedLayers();
    for (auto& point : points) {
        const auto bounds = world::volumeBounds(point.extent);
        const double layerJoules =
            bounds.upperMeters.coordinateZ <= eventLayers.front().upperMeters.coordinateZ ? 1000.0 : 100.0;
        point.internalEnergyJoules = layerJoules / 6;
    }
    world::MatterView matter;
    if (const auto committed = simulation::commitMatter(matter, points, simulation::test::controlLayout); !committed) {
        throw std::runtime_error(committed.error());
    }
    return matter;
}

[[nodiscard]] inline std::array<double, 2> eventEnergies(const world::MatterView& matter) {
    std::array<double, 2> energies{};
    for (std::size_t layer = 0; layer < eventLayers.size(); ++layer) {
        const auto reading = world::readVolume(matter, eventLayers[layer]);
        if (!reading || reading->fields != matter->fields) {
            throw std::runtime_error(reading ? "event volume outside committed revision" : reading.error());
        }
        energies[layer] = reading->internalEnergyJoules;
    }
    return energies;
}
} // namespace derivean::engine::test
