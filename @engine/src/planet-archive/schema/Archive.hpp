#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "planet-archive/schema/Metadata.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include <cstddef>
#include <memory>
#include <vector>

namespace derivean::engine::planetArchive {
struct Archive {
    Metadata metadata;
    std::shared_ptr<const world::MaterialFields> matter;
    simulation::time::SampleTime time;
    std::vector<std::size_t> layerByPoint;
    std::vector<std::byte> continuation;
};
} // namespace derivean::engine::planetArchive
