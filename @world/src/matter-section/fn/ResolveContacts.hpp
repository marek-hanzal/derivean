#pragma once
#include "matter-section/schema/SectionContact.hpp"
#include "matter-section/schema/SectionReading.hpp"
#include <span>

namespace derivean::world {
void resolveContacts(SectionReading& reading, double area, std::span<const SectionContact> surfaces);
} // namespace derivean::world
