#include "damped-oscillator/fn/AdvanceDampedOscillator.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::dampedOscillator {

namespace {

// The off-diagonal weights for normalized rate and displacement have equal magnitude and opposite signs.
struct OscillatorStepWeights {
    double displacementWeight;
    double couplingWeight;
    double rateWeight;
};

[[nodiscard]] OscillatorStepWeights computeStepWeights(double dampingRatio, double time) noexcept {
    if (dampingRatio > 1.0) {
        const double halfSeparation =
            std::min(dampingRatio, std::sqrt(dampingRatio - 1.0) * std::sqrt(dampingRatio + 1.0));
        const double halfFastRate = 0.5 * dampingRatio + 0.5 * halfSeparation;
        // The roots' product is one. The reciprocal avoids subtracting nearly equal rates in highly viscous systems.
        const double slowRate = 0.5 / halfFastRate;
        const double slowDecay = std::exp(-slowRate * time);
        const double fastDecay = std::exp(-2.0 * (halfFastRate * time));
        const double coupling = slowDecay * (-0.5 * std::expm1(-2.0 * (halfSeparation * time)) / halfSeparation);
        return {slowDecay + slowRate * coupling, coupling, fastDecay - slowRate * coupling};
    }

    const double decay = std::exp(-dampingRatio * time);
    // At critical damping the sine over its frequency approaches the elapsed time.
    const double frequency = std::sqrt((1.0 - dampingRatio) * (1.0 + dampingRatio));
    const double phase = frequency * time;
    const double cosine = decay * std::cos(phase);
    const double coupling = frequency == 0.0 ? decay * time : decay * (std::sin(phase) / frequency);
    return {cosine + dampingRatio * coupling, coupling, cosine - dampingRatio * coupling};
}

} // namespace

std::optional<DampedOscillatorState> advanceDampedOscillator(DampedOscillatorState state,
                                                             double naturalFrequencyRadiansPerSecond,
                                                             double dampingRatePerSecond, double stepSeconds) noexcept {
    if (!std::isfinite(naturalFrequencyRadiansPerSecond) || naturalFrequencyRadiansPerSecond <= 0.0 ||
        !std::isfinite(dampingRatePerSecond) || dampingRatePerSecond < 0.0 || !std::isfinite(stepSeconds) ||
        stepSeconds < 0.0 || !std::isfinite(state.displacement) || !std::isfinite(state.displacementRatePerSecond)) {
        return std::nullopt;
    }
    const double dampingRatio = (0.5 * dampingRatePerSecond) / naturalFrequencyRadiansPerSecond;
    const double time = naturalFrequencyRadiansPerSecond * stepSeconds;
    if (!std::isfinite(dampingRatio) || !std::isfinite(time)) {
        return std::nullopt;
    }
    if (time == 0.0) {
        return state;
    }
    const auto weights = computeStepWeights(dampingRatio, time);
    const double normalizedRate = state.displacementRatePerSecond / naturalFrequencyRadiansPerSecond;
    const DampedOscillatorState next{
        weights.displacementWeight * state.displacement + weights.couplingWeight * normalizedRate,
        (weights.rateWeight * normalizedRate - weights.couplingWeight * state.displacement) *
            naturalFrequencyRadiansPerSecond,
    };
    if (!std::isfinite(next.displacement) || !std::isfinite(next.displacementRatePerSecond)) {
        return std::nullopt;
    }
    return next;
}

} // namespace derivean::simulation::dampedOscillator
