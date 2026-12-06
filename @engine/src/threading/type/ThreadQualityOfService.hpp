#pragma once

#include <cstdint>

namespace derivean::engine::threading {

enum class ThreadQualityOfService : std::uint8_t {
    PerformanceCore = 0,
    EfficiencyCore = 1,
};

} // namespace derivean::engine::threading
