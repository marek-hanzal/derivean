#pragma once
#include "matter-section/schema/SectionPatch.hpp"
#include "matter-section/schema/SectionPlane.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <memory>

namespace derivean::world {
struct SectionReading {
    std::shared_ptr<const MaterialFields> fields;
    SectionPlane plane;
    std::vector<SectionPatch> patches;
};
} // namespace derivean::world
