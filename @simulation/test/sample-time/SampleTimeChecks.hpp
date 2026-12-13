#pragma once
#include "SimulationTestSupport.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <format>
#include <limits>
#include <string>

namespace derivean::simulation::test::sample {
using Integer = boost::multiprecision::cpp_int;
constexpr std::uint64_t horizon = 144'155'116'800'000'000;
constexpr auto maximumIndex = std::numeric_limits<std::uint64_t>::max();

// Cross-multiply raw integers. Expected values never use the clock, rational division or floating point.
inline void requireSeconds(int& failures, const std::string& inputs, const time::ExactSeconds& actual,
                           const Integer& ticks, const Integer& ticksPerSecond = 1,
                           std::source_location location = std::source_location::current()) {
    const bool equal = Integer{numerator(actual)} * ticksPerSecond == ticks * Integer{denominator(actual)};
    const auto description = std::format("{} | expected {}/{} s, actual {} s (exact)", inputs, ticks.str(),
                                         ticksPerSecond.str(), actual.str());
    requireSimulationCondition(failures, equal, description.c_str(), location);
}

void checkPhysicalIntervals(int& failures);
} // namespace derivean::simulation::test::sample
