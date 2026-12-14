#pragma once
#include "matter-section/schema/SectionPatch.hpp"
#include "matter-section/schema/SectionPlane.hpp"
#include "matter-section/schema/SectionPrecision.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <memory>
#include <vector>

namespace derivean::world {
struct SectionReading {
    std::shared_ptr<const MaterialFields> fields;
    SectionPlane plane;
    std::vector<SectionPatch> patches;
    SectionPrecision precision = SectionPrecision::roundedProjection;
};
} // namespace derivean::world
