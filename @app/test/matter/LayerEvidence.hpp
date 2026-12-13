#pragma once

#include "matter-section/schema/SectionReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <string>
#include <utility>
#include <vector>

namespace derivean::application::test {
struct LayerEvidence {
    std::shared_ptr<const world::MaterialFields> fields;
    std::string planSize;
    std::vector<std::pair<std::string, std::string>> rows;
    std::string energyChange;
};

[[nodiscard]] LayerEvidence checkLayerGraph(const world::MatterView& current, const world::SectionReading& section);
} // namespace derivean::application::test
