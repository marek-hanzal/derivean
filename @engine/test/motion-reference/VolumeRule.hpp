#pragma once
#include <boost/math/quadrature/gauss.hpp>

namespace derivean::engine::test::motionReference {
// Three nested unit intervals with a triangular change of variables, not S05 pair quadrature.
// The remaining factors integrate polynomials of degree <= 3 before multiplying by the field.
template <unsigned order> void integrateVolume(const auto& accumulateAt) {
    using Rule = boost::math::quadrature::gauss<double, order>;
    const auto visit = [](const auto& function) {
        for (std::size_t index = 0; index < Rule::abscissa().size(); ++index) {
            const double coordinate = Rule::abscissa()[index];
            const double weight = Rule::weights()[index] / 2;
            function((1 + coordinate) / 2, weight);
            if (coordinate != 0) {
                function((1 - coordinate) / 2, weight);
            }
        }
    };
    visit([&](double first, double firstWeight) {
        visit([&](double second, double secondWeight) {
            visit([&](double third, double thirdWeight) {
                const double factor = (1 - first) * (1 - second);
                const std::array fractions{first, (1 - first) * second, factor * third, factor * (1 - third)};
                accumulateAt(fractions, 6 * (1 - first) * factor * firstWeight * secondWeight * thirdWeight);
            });
        });
    });
}

} // namespace derivean::engine::test::motionReference
