#pragma once

#include "fault-survey/schema/FaultSurvey.hpp"

#include <algorithm>
#include <glm/vec3.hpp>

namespace derivean::render::world {

inline constexpr glm::vec3 closedFaultColor{0.70f, 0.76f, 0.85f};
inline constexpr glm::vec3 openFaultColor{0.17f, 0.91f, 1.f};
inline constexpr glm::vec3 slippedFaultColor{1.f, 0.71f, 0.20f};
inline constexpr glm::vec3 openSlippedFaultColor{1.f, 0.36f, 0.68f};

// The two failure flags record history. A tensile trace can close again and
// opposite slips can cancel the signed offset without erasing the path.
[[nodiscard]] inline glm::vec3 faultColor(const simulation::planet::FaultTrace& trace) noexcept {
    const bool slipped = trace.accumulatedSlipMeters > 0.;
    if (trace.openingMeters > 0.) {
        return slipped ? openSlippedFaultColor : openFaultColor;
    }
    return slipped ? slippedFaultColor : closedFaultColor;
}

[[nodiscard]] inline double faultScaleMeters(const simulation::planet::FaultSurvey& survey) noexcept {
    double maximum = 0.;
    for (const auto& trace : survey.traces) {
        maximum = std::max({maximum, trace.accumulatedSlipMeters, trace.openingMeters});
    }
    return maximum;
}

} // namespace derivean::render::world
