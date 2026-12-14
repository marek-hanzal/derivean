#pragma once
#include <cmath>
#include <expected>
#include <format>
#include <string>
#include <string_view>

namespace derivean::simulation::motion::detail {
[[nodiscard]] inline std::expected<void, std::string> checkResidual(std::string_view quantity, double residual,
                                                                    double allowance, std::string_view unit) {
    if (!std::isfinite(residual) || !std::isfinite(allowance) || std::abs(residual) > allowance) {
        return std::unexpected(
            std::format("{} residual {:.17g} {}, allowance {:.17g} {}", quantity, residual, unit, allowance, unit));
    }
    return {};
}
} // namespace derivean::simulation::motion::detail
