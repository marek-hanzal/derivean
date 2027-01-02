#pragma once

#include "live-surface-time/schema/DayNightTimeScalePreset.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <cstdint>
#include <string_view>

namespace derivean::engine::liveSurfaceTime {

struct DayNightTimeScaleDescriptor {
    DayNightTimeScalePreset preset = DayNightTimeScalePreset::DefaultAccelerated;
    std::uint32_t multiplier = 30U;
    stringIdentifier::StringIdentifier stableKeyIdentifier = stringIdentifier::makeCompileTimeStringIdentifier("30x");
    std::string_view identifier = "30x";
    std::string_view shortLabel = "30×";
    std::string_view buttonLabel = "30×";
    std::string_view description = "Default (48 min/day)";
};

} // namespace derivean::engine::liveSurfaceTime
