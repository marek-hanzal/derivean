#include "gravity-slender/fn/SlenderInteraction.hpp"
#include "gravity-slender/fn/Crossing.hpp"
#include "gravity-slender/fn/FilamentQuadrature.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"

namespace derivean::simulation::gravity {
namespace {
// Keep extreme individual masses and lengths out of intermediate products.
double forceScaleNewtons(const slender::Crossing& frame, double firstMassKilograms, double secondMassKilograms) {
    int firstMassPower, secondMassPower, firstLengthPower, secondLengthPower;
    const double masses =
        std::frexp(firstMassKilograms, &firstMassPower) * std::frexp(secondMassKilograms, &secondMassPower);
    const double lengths = std::frexp(frame.first.halfLengthMeters, &firstLengthPower) *
                           std::frexp(frame.second.halfLengthMeters, &secondLengthPower);
    return std::ldexp(9 * newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * masses /
                          (frame.sine * lengths),
                      firstMassPower + secondMassPower - firstLengthPower - secondLengthPower);
}
} // namespace

std::expected<std::optional<GravityInteraction>, std::string> slenderInteraction(const GravityBody& first,
                                                                                 const GravityBody& second) try {
    const auto frame = slender::crossing(first, second);
    if (!frame) {
        return std::nullopt;
    }
    const double scale = forceScaleNewtons(*frame, first.massKilograms, second.massKilograms);
    if (!std::isnormal(scale) || scale <= 0) {
        return std::unexpected("Unrepresentable crossing gravity scale");
    }
    auto previous = slender::quadrature<10, 5>(*frame, scale);
    for (const auto refine : {slender::quadrature<15, 7>, slender::quadrature<20, 10>, slender::quadrature<30, 15>}) {
        const auto current = refine(*frame, scale);
        if (!resolvedNumbers(previous) || !resolvedNumbers(current)) {
            return std::unexpected("Unrepresentable crossing gravity integral");
        }
        const double change = interactionDifference(previous, current, first, second, current);
        if (!std::isfinite(change)) {
            return std::unexpected("Unresolved crossing gravity scale");
        }
        if (change <= integrationTolerance) {
            return current;
        }
        previous = current;
    }
    return std::unexpected("Crossing gravity did not converge within the quadrature budget");
} catch (const std::bad_alloc&) {
    return std::unexpected("Crossing gravity quadrature allocation failed");
}
} // namespace derivean::simulation::gravity
