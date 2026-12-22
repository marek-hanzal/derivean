#pragma once

#include <cstdint>
#include <string_view>

namespace derivean::application {

struct SurfaceDayTimeJumpPreset {
    std::int64_t durationSeconds = 60;
    std::string_view label = "1m";
};

} // namespace derivean::application
