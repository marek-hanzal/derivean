#pragma once
#include "ShortEventEvidence.hpp"
#include "calculation-execution/schema/Occurrence.hpp"

namespace derivean::engine::test::samples {
// Trial results stay separate from the accepted samples and from the inputs of future iterations.
struct EventTrace {
    std::vector<std::pair<execution::Occurrence, double>> forecasts;
    std::vector<simulation::interval::LocalCoordinate> horizons;
    std::vector<double> alerts;
    std::vector<std::pair<execution::Occurrence, double>> acceptedForecasts;
    std::vector<execution::Occurrence> receivers;
    std::vector<execution::Occurrence> receiverCuts;
    std::vector<execution::Occurrence> independentPasses;
    std::vector<std::pair<std::uint64_t, simulation::interval::LocalCoordinate>> wakes;
    std::vector<EventBoundary> boundaries;
    double sentJoules = 0;
    double returnedJoules = 0;
};
} // namespace derivean::engine::test::samples
