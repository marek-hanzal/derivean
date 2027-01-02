#pragma once

namespace derivean::application::benchmark {

// Order-statistic distribution summary (nearest-rank p50/p99 plus mean, minimum, and maximum).
struct MetricDistributionSummary {
    double fiftiethPercentile = 0.0;
    double ninetyNinthPercentile = 0.0;
    double mean = 0.0;
    double minimum = 0.0;
    double maximum = 0.0;
};

} // namespace derivean::application::benchmark
