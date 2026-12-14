#pragma once
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "planet-interval/schema/CornerDisplacement.hpp"
#include "planet-interval/schema/EndpointBalance.hpp"
#include "planet-run/schema/Revision.hpp"
#include <cstddef>
#include <optional>

namespace derivean::engine::planetInterval {
struct CommittedInterval {
    planetRun::Revision before;
    planetRun::Revision after;
    execution::ExecutionCounts counts;
    std::size_t materialVolumesBefore;
    std::size_t materialVolumesAfter;
    std::optional<EndpointBalance> endpointBalance;
    // Signed endpoint difference of the S05 numerical estimates.
    double gravitationalPotentialEnergyChangeJoules;
    std::optional<double> gravitationalRemapAllowanceJoules;
    std::optional<CornerDisplacement> maximumCornerDisplacement{};
    std::optional<world::Vector3Double> centerOfMassDisplacementMeters{};
};
} // namespace derivean::engine::planetInterval
