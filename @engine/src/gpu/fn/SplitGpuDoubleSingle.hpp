#pragma once

#include <array>

namespace derivean::engine::gpu {

inline std::array<float, 2> splitGpuDoubleSingle(double value) noexcept {
    const auto high = static_cast<float>(value);
    return {high, static_cast<float>(value - static_cast<double>(high))};
}

} // namespace derivean::engine::gpu
