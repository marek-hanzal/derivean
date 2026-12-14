#include "gravity-slender/fn/SlenderInteraction.hpp"
#include "gravity-slender/fn/Crossing.hpp"
#include "gravity-slender/fn/FilamentQuadrature.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include <array>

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
    // In R² = (x + y cos θ)² + (y sin θ)² + h² the narrow axial variation can
    // be smaller than the central node interval of the finest ordinary length rule.
    // Reallocate its product budget to the lengths while still refining both shares.
    using slender::quadrature;
    constexpr std::array ordinary{quadrature<10, 5>, quadrature<15, 7>, quadrature<20, 10>, quadrature<30, 15>};
    constexpr std::array axial{quadrature<25, 3>, quadrature<40, 4>, quadrature<50, 5>, quadrature<64, 7>};
    const double centralSpacing = boost::math::quadrature::gauss<double, 30>::abscissa().front();
    const auto& rules = frame->sine < centralSpacing ? axial : ordinary;
    auto previous = rules.front()(*frame, scale);
    for (std::size_t index = 1; index < rules.size(); ++index) {
        const auto current = rules[index](*frame, scale);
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
