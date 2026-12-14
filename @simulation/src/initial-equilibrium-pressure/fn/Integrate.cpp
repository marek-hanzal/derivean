#include "initial-equilibrium-pressure/fn/Integrate.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <boost/math/quadrature/gauss.hpp>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::simulation::initialEquilibrium {
namespace {
// Fraction of each tetrahedron below the affine shell coordinate. See docs/initial-equilibrium.md.
std::array<double, 3> cumulativeVolumes(double fraction) {
    const double square = fraction * fraction;
    return {fraction * (3 - fraction * (3 - fraction)), square * (3 - 2 * fraction), square * fraction};
}

double partialMassKilograms(const Column& column, const std::array<double, 3>& volumes) {
    return std::inner_product(column.massKilograms.begin(), column.massKilograms.end(), volumes.begin(), 0.);
}

// Use the same enclosed mass and its derivative for both the weight and the binding energy.
// Gauss nodes lie strictly inside the shell, so the regular central limit needs no radius floor.
Load integrateFrom(const hydrostatic::RadialShell& shell, const Column& column, double lowerFraction) {
    using Quadrature = boost::math::quadrature::gauss<double, 20>;
    const double halfWidth = (1 - lowerFraction) / 2;
    const auto [first, middle, last] = column.massKilograms;
    Load result{};
    for (std::size_t index = 0; index < Quadrature::abscissa().size(); ++index) {
        const double weight = halfWidth * Quadrature::weights()[index];
        for (const double sign : {-1., 1.}) {
            const double fraction = lowerFraction + halfWidth * (1 + sign * Quadrature::abscissa()[index]);
            const double remainder = 1 - fraction;
            const auto volumes = cumulativeVolumes(fraction);
            const double radiusMeters = std::lerp(shell.innerRadiusMeters, shell.outerRadiusMeters, fraction);
            const double enclosedKilograms = column.enclosedKilograms + partialMassKilograms(column, volumes);
            const double massElementKilograms =
                3 * weight *
                (first * remainder * remainder + 2 * middle * remainder * fraction + last * fraction * fraction);
            const double bindingMagnitudeJoules =
                gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * enclosedKilograms *
                massElementKilograms / radiusMeters;
            const double risePascals =
                bindingMagnitudeJoules / (4 * std::numbers::pi * radiusMeters * radiusMeters * radiusMeters);
            result.bindingEnergyJoules -= bindingMagnitudeJoules;
            result.risePascals += risePascals;
            for (std::size_t part = 0; part < volumes.size(); ++part) {
                result.meanRisePascals[part] += risePascals * volumes[part];
            }
        }
    }
    return result;
}
} // namespace

Load integrate(const hydrostatic::RadialShell& shell, const Column& column) {
    return integrateFrom(shell, column, 0);
}

double halfMassPressurePascals(const hydrostatic::RadialShell& shell, const Column& column) {
    const double halfMassKilograms = world::componentMassKilograms(shell.components) / 2;
    double lower = 0;
    double upper = 1;
    while (true) {
        const double middle = std::midpoint(lower, upper);
        if (middle == lower || middle == upper) {
            return shell.outerPressurePascals + integrateFrom(shell, column, middle).risePascals;
        }
        if (partialMassKilograms(column, cumulativeVolumes(middle)) < halfMassKilograms) {
            lower = middle;
        } else {
            upper = middle;
        }
    }
}
} // namespace derivean::simulation::initialEquilibrium
