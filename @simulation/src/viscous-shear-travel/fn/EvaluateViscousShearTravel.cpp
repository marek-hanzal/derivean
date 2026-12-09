#include "viscous-shear-travel/fn/EvaluateViscousShearTravel.hpp"

#include "viscous-momentum-exchange/fn/AdvanceViscousMomentum.hpp"

#include <cmath>

namespace derivean::simulation::viscousShearTravel {

namespace {

[[nodiscard]] double meanExchangedFraction(double relaxationTimes) noexcept {
    if (relaxationTimes < 1e-3) {
        // Taylor expansion of 1 - (1 - exp(-x))/x avoids cancellation near zero.
        return relaxationTimes * (0.5 + relaxationTimes * (-1.0 / 6.0 +
            relaxationTimes * (1.0 / 24.0 - relaxationTimes / 120.0)));
    }
    return 1.0 + std::expm1(-relaxationTimes) / relaxationTimes;
}

} // namespace

std::optional<ViscousShearTravel> evaluateViscousShearTravel(viscousMomentumExchange::ViscousMomentumFace face,
    viscousMomentumExchange::ViscousMomentumState initial, double elapsedSeconds) noexcept {
    using namespace viscousMomentumExchange;
    const auto momentum = advanceViscousMomentum(face, initial, elapsedSeconds);
    if (!momentum) return std::nullopt;
    const double firstSpeed = initial.firstMomentumKilogramMetersPerSecond / face.firstMassKilograms;
    const double secondSpeed = initial.secondMomentumKilogramMetersPerSecond / face.secondMassKilograms;
    const double relaxation = *computeViscousMomentumRelaxationSeconds(face);
    const double totalMass = face.firstMassKilograms + face.secondMassKilograms;
    const double speedExchange = (firstSpeed - secondSpeed) * meanExchangedFraction(elapsedSeconds / relaxation);
    const double firstDisplacement = (firstSpeed - speedExchange * face.secondMassKilograms / totalMass) * elapsedSeconds;
    const double secondDisplacement = (secondSpeed + speedExchange * face.firstMassKilograms / totalMass) * elapsedSeconds;
    if (!std::isfinite(firstDisplacement) || !std::isfinite(secondDisplacement)) return std::nullopt;
    return ViscousShearTravel{*momentum, firstDisplacement, secondDisplacement};
}

} // namespace derivean::simulation::viscousShearTravel
