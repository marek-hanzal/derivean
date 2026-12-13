#pragma once

#include "matter-section/schema/SectionReading.hpp"
#include <string>

namespace derivean::application::test {
struct SectionReport {
    world::SectionReading layers;
    world::SectionReading band;
    std::string layerTotals;
    std::string velocities;
    std::string bandTotals;
    std::string topTotals;
    std::string voxelTotals;
};

[[nodiscard]] SectionReport measureSections(double depth);
[[nodiscard]] bool saveSections(const SectionReport& report, const char* destination);
[[nodiscard]] std::string sectionLabels(const SectionReport& report);
void measureIndex();
void checkSectionProjection();
} // namespace derivean::application::test
