#pragma once

#include "iron/constant/Parameters.hpp"
#include <cmath>

namespace derivean::simulation::iron {
// Dorogokupets et al. (2017), equations 19–21. Entropy is minus the temperature derivative.
[[nodiscard]] inline double magneticFreeEnergyJoulesPerMole(double temperatureKelvin,
                                                            double& entropyJoulesPerMoleKelvin) {
    constexpr double criticalTemperatureKelvin = 1043.;
    constexpr double normalization = 518. / 1125. + 11692. / 15975. * 1.5;
    const double scale = gasConstantJoulesPerMoleKelvin * std::log1p(2.22) / normalization;
    const double ratio = temperatureKelvin / criticalTemperatureKelvin;
    if (ratio <= 1.) {
        const double third = ratio * ratio * ratio;
        const double ninth = third * third * third;
        const double fifteenth = ninth * third * third;
        constexpr double factor = 474. / 497. * 1.5;
        entropyJoulesPerMoleKelvin = scale * factor * (4. * third / 6. + 10. * ninth / 135. + 16. * fifteenth / 600.);
        return -scale * temperatureKelvin *
               (79. / (56. * ratio) + factor * (third / 6. + ninth / 135. + fifteenth / 600.));
    }
    const double inverse = 1. / ratio;
    const double fifth = inverse * inverse * inverse * inverse * inverse;
    const double fifteenth = fifth * fifth * fifth;
    const double twentyFifth = fifteenth * fifth * fifth;
    entropyJoulesPerMoleKelvin =
        scale * (normalization - 4. * fifth / 10. - 14. * fifteenth / 315. - 24. * twentyFifth / 1500.);
    return -scale * temperatureKelvin * (normalization + fifth / 10. + fifteenth / 315. + twentyFifth / 1500.);
}
} // namespace derivean::simulation::iron
