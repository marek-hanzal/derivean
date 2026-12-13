#pragma once

#include "LayerReadings.hpp"
#include "calculation-samples/ShortEventEvidence.hpp"

namespace derivean::application::test {
struct ExecutionSection {
    world::SectionReading section;
    LayerReadings layers;
    world::VolumeReading total;
    double kineticEnergyJoules;
};

[[nodiscard]] std::string executionLabels(const ExecutionSection& before, const ExecutionSection& after,
                                          const engine::test::ShortEventEvidence& event);
} // namespace derivean::application::test
