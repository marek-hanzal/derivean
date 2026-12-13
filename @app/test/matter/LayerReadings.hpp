#pragma once

#include "matter-query/fn/ReadMatter.hpp"
#include "matter-section/schema/SectionReading.hpp"

namespace derivean::application::test {
struct LayerReadings {
    world::VolumeReading lower;
    world::VolumeReading upper;
};

[[nodiscard]] LayerReadings readLayers(const world::MatterView& current, const world::SectionReading& section);
[[nodiscard]] world::MatterView changeUpperEnergy(world::MatterView current, const world::VolumeReading& upper);
void checkUnchanged(const world::MatterView& current, const world::MaterialFields& before,
                    const world::SectionReading& section);
} // namespace derivean::application::test
