#include "parallel-brittle-bonds/fn/EvaluateParallelBondLoading.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::parallelBrittleBonds {

namespace {

[[nodiscard]] ParallelBondReading measureBondLoading(ParallelBondReading reading, const ParallelBondLoading& loading,
    double remainingStiffness, double imposedDisplacementMeters, double ageSeconds) noexcept {
    const double driver = loading.driverStiffnessNewtonsPerMeter;
    const double jointDisplacement = (driver / (driver + remainingStiffness)) * imposedDisplacementMeters;
    for (std::size_t contact = 0; contact < loading.supportStiffnessNewtonsPerMeter.size(); ++contact) {
        reading.supportForceNewtons[contact] = reading.failureAgeSeconds[contact] ? 0.0 : loading.supportStiffnessNewtonsPerMeter[contact] * jointDisplacement;
    }
    reading.elasticEnergyJoules = 0.5 * remainingStiffness * jointDisplacement * imposedDisplacementMeters;
    reading.imposedDisplacementMeters = imposedDisplacementMeters;
    reading.ageSeconds = ageSeconds;
    return reading;
}

} // namespace

ParallelBondReading sampleIntactParallelBondLoading(
    const ParallelBondLoading& loading, double imposedDisplacementMeters, double ageSeconds) noexcept {
    return measureBondLoading({}, loading,
        loading.supportStiffnessNewtonsPerMeter[0] + loading.supportStiffnessNewtonsPerMeter[1],
        imposedDisplacementMeters, ageSeconds);
}

ParallelBondReading evaluateParallelBondLoading(const std::optional<ParallelBondReading>& previous,
    const ParallelBondLoading& loading, double imposedDisplacementMeters, double ageSeconds) noexcept {
    auto reading = previous.value_or(ParallelBondReading{});
    double lastDisplacement = previous ? previous->imposedDisplacementMeters : imposedDisplacementMeters;
    double lastAge = previous ? previous->ageSeconds : ageSeconds;
    const double driver = loading.driverStiffnessNewtonsPerMeter;
    const auto& supports = loading.supportStiffnessNewtonsPerMeter;
    double remainingStiffness = 0.0;
    for (std::size_t contact = 0; contact < supports.size(); ++contact) {
        if (!reading.failureAgeSeconds[contact]) remainingStiffness += supports[contact];
    }

    while (remainingStiffness > 0.0) {
        double criticalDisplacement = std::numeric_limits<double>::infinity();
        double releasedStiffness = 0.0;
        std::size_t failingContact = supports.size();
        for (std::size_t contact = 0; contact < supports.size(); ++contact) {
            if (reading.failureAgeSeconds[contact]) continue;
            // Difference in the two equivalent series stiffnesses, factored to avoid cancellation.
            const double stiffnessLoss = supports[contact] * (driver / (driver + remainingStiffness)) *
                (driver / (driver + (remainingStiffness - supports[contact])));
            const double threshold = std::sqrt(loading.separationWorkJoules[contact] / (0.5 * stiffnessLoss));
            if (threshold < criticalDisplacement) {
                criticalDisplacement = threshold;
                releasedStiffness = stiffnessLoss;
                failingContact = contact;
            }
        }
        if (failingContact == supports.size() || imposedDisplacementMeters < criticalDisplacement) break;

        const double eventDisplacement = std::max(lastDisplacement, criticalDisplacement);
        if (eventDisplacement > lastDisplacement) {
            const double fraction = (eventDisplacement - lastDisplacement) / (imposedDisplacementMeters - lastDisplacement);
            lastAge = std::lerp(lastAge, ageSeconds, fraction);
        }
        lastDisplacement = eventDisplacement;
        const double cost = loading.separationWorkJoules[failingContact];
        reading.failureAgeSeconds[failingContact] = lastAge;
        reading.fractureWorkJoules += cost;
        reading.releasedMechanicalEnergyJoules += std::max(0.0,
            0.5 * releasedStiffness * (eventDisplacement - criticalDisplacement) * (eventDisplacement + criticalDisplacement));
        remainingStiffness -= supports[failingContact];
        if (reading.failureAgeSeconds[0] && reading.failureAgeSeconds[1]) remainingStiffness = 0.0;
    }

    return measureBondLoading(reading, loading, remainingStiffness, imposedDisplacementMeters, ageSeconds);
}

} // namespace derivean::simulation::parallelBrittleBonds
