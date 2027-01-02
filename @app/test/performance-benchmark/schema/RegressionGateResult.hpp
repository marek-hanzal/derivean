#pragma once

#include <string>
#include <vector>

namespace derivean::application::benchmark {

// Single failed metric threshold reported by the automated performance regression gate.
struct RegressionGateViolation {
    std::string metricName;
    std::string unit;
    double actualValue = 0.0;
    double baselineValue = 0.0;
    double maximumAllowedValue = 0.0;
};

// Overall outcome of comparing a measured benchmark report against its baseline thresholds.
struct RegressionGateResult {
    bool evaluated = false;
    bool passed = true;
    std::string baselinePath;
    std::string matchedPlatformProfile;
    std::vector<RegressionGateViolation> violations;
};

} // namespace derivean::application::benchmark
