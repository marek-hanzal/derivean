#pragma once
#include "matter-section/schema/SectionContact.hpp"
#include "matter-section/schema/SectionReading.hpp"
#include "spatial-index/schema/MatterSnapshot.hpp"
#include <span>

namespace derivean::world {
void classifySurfaces(std::span<SectionContact> surfaces, const SectionPlane& plane, const MatterSnapshot& snapshot);
void resolveContacts(SectionReading& reading, double area, std::span<SectionContact> surfaces,
                     const MatterSnapshot& snapshot);
} // namespace derivean::world
