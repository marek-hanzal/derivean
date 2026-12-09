#include "vertical-drop/fn/EvaluateVerticalDrop.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::verticalDrop {

std::optional<VerticalDropReading> evaluateVerticalDrop(double massKilograms, double clearanceMeters,
    double gravityMetersPerSecondSquared, double elapsedSeconds) noexcept {
    const auto positiveFinite = [](double value) { return value > 0.0 && std::isfinite(value); };
    if (!positiveFinite(massKilograms) || !positiveFinite(clearanceMeters) || !positiveFinite(gravityMetersPerSecondSquared) ||
        !std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0) return std::nullopt;
    const double contactSeconds = std::sqrt(2.0 * (clearanceMeters / gravityMetersPerSecondSquared));
    if (!positiveFinite(contactSeconds)) return std::nullopt;
    if (elapsedSeconds < contactSeconds) {
        const double speed = gravityMetersPerSecondSquared * elapsedSeconds;
        if (!std::isfinite(speed)) return std::nullopt;
        return VerticalDropReading{std::max(0.0, std::fma(-0.5 * speed, elapsedSeconds, clearanceMeters)), speed, 0.0, 0.0, false};
    }
    const double contactSpeed = gravityMetersPerSecondSquared * contactSeconds;
    const double energy = massKilograms * gravityMetersPerSecondSquared * clearanceMeters;
    const double impulse = massKilograms * contactSpeed;
    if (!positiveFinite(energy) || !positiveFinite(impulse)) return std::nullopt;
    return VerticalDropReading{0.0, 0.0, energy, impulse, true};
}

} // namespace derivean::simulation::verticalDrop
