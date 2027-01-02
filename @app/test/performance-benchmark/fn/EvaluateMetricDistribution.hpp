#pragma once

#include "performance-benchmark/schema/MetricDistributionSummary.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

namespace derivean::application::benchmark {

// Computes nearest-rank percentile (matching DiagnosticHud performance overlay convention) on a pre-sorted sample span.
[[nodiscard]] inline double evaluateNearestRankPercentile(std::span<const double> sortedValues,
                                                          double fraction) noexcept {
    if (sortedValues.empty()) {
        return 0.0;
    }
    const double clampedFraction = std::clamp(fraction, 0.0, 1.0);
    const auto rank = static_cast<std::size_t>(std::ceil(clampedFraction * static_cast<double>(sortedValues.size())));
    const std::size_t index = std::min(sortedValues.size() - 1U, rank > 0U ? (rank - 1U) : 0U);
    return sortedValues[index];
}

// Summarizes an unsorted span of finite metric samples into nearest-rank p50, p99, mean, minimum, and maximum.
[[nodiscard]] inline MetricDistributionSummary evaluateMetricDistribution(std::span<const double> values) {
    if (values.empty()) {
        return {};
    }
    std::vector<double> sortedValues(values.begin(), values.end());
    std::ranges::sort(sortedValues);

    double total = 0.0;
    for (const double sampleValue : sortedValues) {
        total += sampleValue;
    }
    return MetricDistributionSummary{
        .fiftiethPercentile = evaluateNearestRankPercentile(sortedValues, 0.50),
        .ninetyNinthPercentile = evaluateNearestRankPercentile(sortedValues, 0.99),
        .mean = total / static_cast<double>(sortedValues.size()),
        .minimum = sortedValues.front(),
        .maximum = sortedValues.back(),
    };
}

} // namespace derivean::application::benchmark
