#include "mantle/fn/MantleStokesInternal.hpp"

#include "core/fn/Exact.hpp"

#include <cassert>
#include <cmath>
#include <utility>

namespace derivean::mantle {
namespace {

using InterfaceSystem = std::array<std::array<double, 9>, 8>;

std::array<double, 8> solveInterfaceSystem(InterfaceSystem equations) {
    for (int column = 0; column < 8; ++column) {
        int pivot = column;
        for (int row = column + 1; row < 8; ++row) {
            if (std::abs(equations[row][column]) > std::abs(equations[pivot][column])) pivot = row;
        }
        std::swap(equations[column], equations[pivot]);
        assert(equations[column][column] != 0.0);
        for (int row = column + 1; row < 8; ++row) {
            const double factor = equations[row][column] / equations[column][column];
            for (int j = column + 1; j < 9; ++j) equations[row][j] -= factor * equations[column][j];
        }
    }
    std::array<double, 8> coefficients{};
    for (int row = 7; row >= 0; --row) {
        double rhs = equations[row][8];
        for (int j = row + 1; j < 8; ++j) rhs -= equations[row][j] * coefficients[j];
        coefficients[row] = rhs / equations[row][row];
    }
    return coefficients;
}

} // namespace

StokesRadialSample stokesPowerSample(double x, double exponent, double reference) {
    const double value = core::exact::pow(x / reference, exponent);
    const double slope = exponent * value / x;
    const double curvature = (exponent - 1.0) * slope / x;
    return {value, slope, curvature, (exponent - 2.0) * curvature / x};
}

StokesRadialSample stokesParticularModeSample(double x, double eigenvalue, double baseRadius, double weightScale) {
    // Solves D_l² p = -weightScale * 4(x-x0)(1-x)/((1-x0)² x) analytically.
    const double depth = 1.0 - baseRadius;
    const double scale = weightScale * 4.0 / (depth * depth);
    const std::array rhs{scale * baseRadius, -scale * (1.0 + baseRadius), scale};
    StokesRadialSample sample;
    for (int i = 0; i < int(rhs.size()); ++i) {
        const double n = 3.0 + i;
        const double a = n * (n + 1.0) - eigenvalue;
        const double b = (n - 2.0) * (n - 1.0) - eigenvalue;
        double denominator = a * b;
        auto term = stokesPowerSample(x, n, 1.0);
        if (denominator == 0.0) {
            denominator = (2.0 * n + 1.0) * b + (2.0 * n - 3.0) * a;
            const double logX = core::exact::log(x);
            const double v = term.value, s = term.slope, c = term.curvature, j = term.jerk;
            term = {
                v * logX,
                s * logX + v / x,
                c * logX + (2.0 * s - v / x) / x,
                j * logX + (3.0 * c - (3.0 * s - 2.0 * v / x) / x) / x,
            };
        }
        const double weight = rhs[i] / denominator;
        sample.value += weight * term.value;
        sample.slope += weight * term.slope;
        sample.curvature += weight * term.curvature;
        sample.jerk += weight * term.jerk;
    }
    return sample;
}

StokesRadialSample evaluateStokesLayerForcing(const StokesLayerForcing& forcing, double x, double eigenvalue) {
    if (forcing.first.weightScale == 0.0 && forcing.second.weightScale == 0.0) return {};
    const auto first = stokesParticularModeSample(x, eigenvalue, forcing.first.baseRadius, forcing.first.weightScale);
    if (forcing.second.weightScale == 0.0) return first;
    const auto second = stokesParticularModeSample(x, eigenvalue, forcing.second.baseRadius, forcing.second.weightScale);
    return {first.value + second.value, first.slope + second.slope,
            first.curvature + second.curvature, first.jerk + second.jerk};
}

// Solves the 2-layer free-slip spherical-shell poloidal Stokes BVP (Hager 1984; Hager & Richards 1989;
// Kramer, Davies & Wilson 2021 §2.3) for arbitrary viscosity jump `viscRatio` across `interfaceRadius`
// and layer particular forcing specifications. Returns the 8 homogeneous coefficients.
std::array<double, 8> solveStokesTwoLayerCoefficients(int degree, double viscRatio, double interfaceRadius,
                                                      const StokesLayerForcing& layer1, const StokesLayerForcing& layer2) {
    const double l = degree;
    const double eigenvalue = l * (l + 1.0);
    const std::array powers{l, -l - 1.0, l + 2.0, 1.0 - l};
    const std::array ref1{interfaceRadius, StokesInnerRadius, interfaceRadius, StokesInnerRadius};
    const std::array ref2{1.0, interfaceRadius, 1.0, interfaceRadius};

    InterfaceSystem equations{};
    // Rows 0..1: impermeable free-slip CMB (p1(a) = 0, p1''(a) = 0)
    {
        const double curvScale = StokesInnerRadius * StokesInnerRadius / (1.0 + eigenvalue);
        const auto part = evaluateStokesLayerForcing(layer1, StokesInnerRadius, eigenvalue);
        for (int i = 0; i < 4; ++i) {
            const auto term = stokesPowerSample(StokesInnerRadius, powers[i], ref1[i]);
            equations[0][i] = term.value;
            equations[1][i] = term.curvature * curvScale;
        }
        equations[0][8] = -part.value;
        equations[1][8] = -part.curvature * curvScale;
    }
    // Rows 2..3: impermeable free-slip top (p2(1) = 0, p2''(1) = 0)
    {
        const double curvScale = 1.0 / (1.0 + eigenvalue);
        const auto part = evaluateStokesLayerForcing(layer2, 1.0, eigenvalue);
        for (int i = 0; i < 4; ++i) {
            const auto term = stokesPowerSample(1.0, powers[i], ref2[i]);
            equations[2][4 + i] = term.value;
            equations[3][4 + i] = term.curvature * curvScale;
        }
        equations[2][8] = -part.value;
        equations[3][8] = -part.curvature * curvScale;
    }
    // Rows 4..7: continuity of u_r, u_t, tau_{r,theta}, and tau_{rr} at interfaceRadius
    {
        const double x = interfaceRadius;
        const double invX = 1.0 / x;
        const double invX2 = invX * invX;
        const double curvScale = x * x / (1.0 + eigenvalue);
        const auto p1 = evaluateStokesLayerForcing(layer1, x, eigenvalue);
        const auto p2 = evaluateStokesLayerForcing(layer2, x, eigenvalue);
        const auto shearStress = [&](const StokesRadialSample& s) {
            return -s.curvature + (2.0 - eigenvalue) * invX2 * s.value;
        };
        const auto normalStress = [&](const StokesRadialSample& s) {
            return x * s.jerk + 3.0 * s.curvature - 3.0 * eigenvalue * invX * s.slope
                 + 3.0 * eigenvalue * invX2 * s.value;
        };
        for (int i = 0; i < 4; ++i) {
            const auto t1 = stokesPowerSample(x, powers[i], ref1[i]);
            const auto t2 = stokesPowerSample(x, powers[i], ref2[i]);
            equations[4][i] = t1.value;
            equations[4][4 + i] = -t2.value;
            equations[5][i] = x * t1.slope;
            equations[5][4 + i] = -x * t2.slope;
            equations[6][i] = viscRatio * shearStress(t1) * curvScale;
            equations[6][4 + i] = -shearStress(t2) * curvScale;
            equations[7][i] = viscRatio * normalStress(t1) * curvScale;
            equations[7][4 + i] = -normalStress(t2) * curvScale;
        }
        equations[4][8] = p2.value - p1.value;
        equations[5][8] = x * (p2.slope - p1.slope);
        equations[6][8] = (shearStress(p2) - viscRatio * shearStress(p1)) * curvScale;
        equations[7][8] = (normalStress(p2) - viscRatio * normalStress(p1)) * curvScale;
    }
    return solveInterfaceSystem(equations);
}

// Dimensionless outer-boundary radial normal stress tau_rr(1) = -p(1) + 2 * eta_upper * du_r/dr|_{r=1}
// in the poloidal convention u_r = -l(l+1) p / x (Kramer et al. 2021 §2.3; Hager & Richards 1989).
double evaluateStokesTopNormalStress(int degree, double interfaceRadius, const std::array<double, 8>& c,
                                     const StokesLayerForcing& layer2) {
    const double l = degree;
    const double eigenvalue = l * (l + 1.0);
    const std::array powers{l, -l - 1.0, l + 2.0, 1.0 - l};
    const std::array ref2{1.0, interfaceRadius, 1.0, interfaceRadius};
    auto top = evaluateStokesLayerForcing(layer2, 1.0, eigenvalue);
    for (int i = 0; i < 4; ++i) {
        const auto term = stokesPowerSample(1.0, powers[i], ref2[i]);
        top.value += c[4 + i] * term.value;
        top.slope += c[4 + i] * term.slope;
        top.curvature += c[4 + i] * term.curvature;
        top.jerk += c[4 + i] * term.jerk;
    }
    return top.jerk + 3.0 * top.curvature - 3.0 * eigenvalue * top.slope + 3.0 * eigenvalue * top.value;
}

} // namespace derivean::mantle
