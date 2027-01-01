#pragma once

#include <cstdint>
#include <string>

namespace derivean::engine::surfaceInspection {

// One active (weight > 0) GPU Meso evolution operator with its strength and compact key parameters.
struct MesoOperatorInspection {
    std::string operatorName;
    double weight = 0.0;
    std::uint32_t iterationCount = 0U;
    std::string parameterSummary;

    [[nodiscard]] bool operator==(const MesoOperatorInspection&) const = default;
};

} // namespace derivean::engine::surfaceInspection
