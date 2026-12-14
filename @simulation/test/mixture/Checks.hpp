#pragma once
#include "SimulationTestSupport.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <format>

namespace derivean::simulation::test::mixture {
using namespace thermodynamics;
using State = std::expected<ThermodynamicState, ThermodynamicError>;

inline bool accepted(int& failures, const State& result, const char* description) {
    const auto detail =
        result ? std::string(description) : std::format("{} failed with {}", description, result.error().reason);
    requireSimulationCondition(failures, result.has_value(), detail.c_str());
    return result.has_value();
}

inline void rejected(int& failures, const State& result, ThermodynamicFailure failure, const char* description) {
    const auto detail = std::format(
        "{} expected failure {}, got {}", description, static_cast<int>(failure),
        result ? "a state" : std::format("{} ({})", static_cast<int>(result.error().failure), result.error().reason));
    requireSimulationCondition(failures, !result && result.error().failure == failure && !result.error().reason.empty(),
                               detail.c_str());
}

void checkSolidusIntersection(int& failures);
void checkIntersectionReplay(int& failures);
void checkCompressible(int& failures);
void checkDiscontinuities(int& failures);
void checkRejections(int& failures);
} // namespace derivean::simulation::test::mixture
