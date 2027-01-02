#pragma once

#include <cstdint>
#include <string>

namespace derivean::application::benchmark {

// Baseline metric reference value paired with an explicit regression ceiling (relative margin + absolute floor).
struct MetricRegressionBudget {
    double baselineValue = 0.0;
    double relativeMargin = 0.0;
    double absoluteFloor = 0.0;

    [[nodiscard]] constexpr double maximumAllowedValue() const noexcept {
        const double relativeAllowance = baselineValue * relativeMargin;
        const double effectiveAllowance = relativeAllowance > absoluteFloor ? relativeAllowance : absoluteFloor;
        return baselineValue + effectiveAllowance;
    }
};

// Resolved platform-specific regression baseline ceilings for one benchmark run.
struct RegressionBaseline {
    std::uint32_t schemaVersion = 1U;
    std::string matchedPlatformProfile;
    MetricRegressionBudget cpuMedianMilliseconds{};
    MetricRegressionBudget cpuNinetyNinthMilliseconds{};
    MetricRegressionBudget gpuMedianMilliseconds{};
    MetricRegressionBudget gpuNinetyNinthMilliseconds{};
    MetricRegressionBudget videoMemoryMegabytes{};
    MetricRegressionBudget allocationsMedianPerFrame{};
    MetricRegressionBudget allocationsNinetyNinthPerFrame{};
    MetricRegressionBudget drawCallsNinetyNinthPerFrame{};
};

} // namespace derivean::application::benchmark
