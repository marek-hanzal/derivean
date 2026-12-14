#pragma once

#include "LayerEvidence.hpp"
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

[[nodiscard]] world::MatterView buildSeparatedLayers();
[[nodiscard]] SectionReport measureSections(const world::MatterView& layers, double depth);
[[nodiscard]] bool saveSections(const SectionReport& report, const char* destination,
                                const LayerEvidence* evidence = nullptr);
[[nodiscard]] std::string sectionLabels(const SectionReport& report, const LayerEvidence* evidence);
[[nodiscard]] bool saveExecutionSection(const char* destination);
[[nodiscard]] bool saveThermalCycle(const char* destination);
void measureIndex();
void checkSectionProjection();
} // namespace derivean::application::test
