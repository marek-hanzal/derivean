#include "sphere/fn/MantleStokes.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/constant/Mantle.hpp"

#include <array>
#include <cassert>
#include <cmath>
#include <utility>

namespace derivean::sim {
namespace {

constexpr int MaxDegree = 128; // maximum supported by SpectralBasis
constexpr double InnerRadius = (PlanetRadius - MantleShellDepthM) / PlanetRadius;
constexpr double ChannelBase = (PlanetRadius - AsthenosphereShearDepthM) / PlanetRadius;
static_assert(0.0 < InnerRadius && InnerRadius < ChannelBase && ChannelBase < 1.0);

struct RadialSample {
    double value{};
    double slope{};
    double curvature{};
};

RadialSample powerSample(double x, double exponent, double reference) {
    const double value = exact::pow(x / reference, exponent);
    const double slope = exponent * value / x;
    return {value, slope, (exponent - 1.0) * slope / x};
}

RadialSample particularSample(double x, double eigenvalue) {
    // A common radial thermal mode vanishes at both reference boundaries.
    // With buoyancy from warm material, D_l² p = -4(x-a)(1-x)/((1-a)² x).
    constexpr double depth = 1.0 - InnerRadius;
    constexpr double scale = 4.0 / (depth * depth);
    constexpr std::array rhs{scale * InnerRadius, -scale * (1.0 + InnerRadius), scale};
    RadialSample sample;
    for (int i = 0; i < int(rhs.size()); ++i) {
        const double n = 3.0 + i;
        const double a = n * (n + 1.0) - eigenvalue;
        const double b = (n - 2.0) * (n - 1.0) - eigenvalue;
        double denominator = a * b;
        auto term = powerSample(x, n, 1.0);
        if (denominator == 0.0) {
            // At a resonant exponent, differentiate D_l² x^n in n.
            // The particular term is x^n log(x) divided by q_l'(n).
            denominator = (2.0 * n + 1.0) * b + (2.0 * n - 3.0) * a;
            const double logX = exact::log(x);
            term = {term.value * logX, term.slope * logX + term.value / x,
                    term.curvature * logX + (2.0 * term.slope - term.value / x) / x};
        }
        const double weight = rhs[i] / denominator;
        sample.value += weight * term.value;
        sample.slope += weight * term.slope;
        sample.curvature += weight * term.curvature;
    }
    return sample;
}

using BoundarySystem = std::array<std::array<double, 5>, 4>;

std::array<double, 4> solveBoundarySystem(BoundarySystem equations) {
    for (int column = 0; column < 4; ++column) {
        int pivot = column;
        for (int row = column + 1; row < 4; ++row) {
            if (std::abs(equations[row][column]) > std::abs(equations[pivot][column])) pivot = row;
        }
        std::swap(equations[column], equations[pivot]);
        assert(equations[column][column] != 0.0);
        for (int row = column + 1; row < 4; ++row) {
            const double factor = equations[row][column] / equations[column][column];
            for (int j = column + 1; j < 5; ++j) equations[row][j] -= factor * equations[column][j];
        }
    }
    std::array<double, 4> coefficients{};
    for (int row = 3; row >= 0; --row) {
        double rhs = equations[row][4];
        for (int j = row + 1; j < 4; ++j) rhs -= equations[row][j] * coefficients[j];
        coefficients[row] = rhs / equations[row][row];
    }
    return coefficients;
}

double tangentialGain(int degree) {
    // Kramer, Davies & Wilson (2021) §2.3, credits/planet.md. The isoviscous
    // poloidal Stokes equation has four homogeneous radial powers. At each
    // impermeable, free-slip boundary p = p'' = 0 (Eqs. 38 and 47–48).
    const double l = degree;
    const double eigenvalue = l * (l + 1.0);
    const std::array powers{l, -l - 1.0, l + 2.0, 1.0 - l};
    // Bound each basis term by 1 on the shell and scale the curvature rows.
    constexpr std::array references{1.0, InnerRadius, 1.0, InnerRadius};
    BoundarySystem equations{};
    for (int boundary = 0; boundary < 2; ++boundary) {
        const double x = boundary == 0 ? InnerRadius : 1.0;
        const double curvatureScale = x * x / (1.0 + eigenvalue);
        const auto particular = particularSample(x, eigenvalue);
        auto& value = equations[2 * boundary];
        auto& curvature = equations[2 * boundary + 1];
        for (int i = 0; i < 4; ++i) {
            const auto term = powerSample(x, powers[i], references[i]);
            value[i] = term.value;
            curvature[i] = term.curvature * curvatureScale;
        }
        value[4] = -particular.value;
        curvature[4] = -particular.curvature * curvatureScale;
    }
    const auto coefficients = solveBoundarySystem(equations);

    // u_t = -(p/x + p') grad_Ω Y_lm (Eq. 28), evaluated inside the shell.
    auto sample = particularSample(ChannelBase, eigenvalue);
    for (int i = 0; i < 4; ++i) {
        const auto term = powerSample(ChannelBase, powers[i], references[i]);
        sample.value += coefficients[i] * term.value;
        sample.slope += coefficients[i] * term.slope;
    }
    return -(sample.value / ChannelBase + sample.slope);
}

} // namespace

std::span<const double> mantleStokesTangentialGains() {
    static const auto gains = [] {
        std::array<double, MaxDegree + 1> table{};
        // A uniform density anomaly is hydrostatic and has no flow.
        for (int l = 1; l <= MaxDegree; ++l) table[l] = tangentialGain(l);
        return table;
    }();
    return gains;
}

} // namespace derivean::sim
