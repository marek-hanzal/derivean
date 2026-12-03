// Cohesive 2-layer free-slip spherical-shell Stokes solver with tangential gain, convective work,
// and surface radial normal stress dynamic-topography admittance kernels (336 lines).
#include "sphere/fn/MantleStokes.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "petrology/constant/Crust.hpp"
#include "mantle/constant/Mantle.hpp"

#include <array>
#include <cassert>
#include <cmath>
#include <utility>

namespace derivean::sim {
namespace {

constexpr int MaxDegree = 128; // maximum supported by SpectralBasis
constexpr double InnerRadius = (geometry::PlanetRadius - mantle::MantleShellDepthM) / geometry::PlanetRadius;
constexpr double ViscosityInterface = (geometry::PlanetRadius - mantle::MantleUpperLayerDepthM) / geometry::PlanetRadius;
constexpr double ChannelBase = (geometry::PlanetRadius - petrology::AsthenosphereShearDepthM) / geometry::PlanetRadius;
constexpr double LowerViscosityRatio = 20.0; // Hager (1984); Bunge et al. (1996); Mitrovica & Forte (2004)
// Radial thermal-buoyancy weighting derived from compressed lower-mantle bridgmanite thermal
// expansivity (alpha_lower = 1.0e-5 K^-1; Chopelas & Boehler 1992; Katsura et al. 2010; CoreHeat.cpp)
// relative to upper-mantle olivine thermal expansivity (alpha_upper = 3.0e-5 K^-1; Parsons & Sclater 1977;
// LithosphereExpansion). The 660 km / 2240 km depth-weighted mean is 1.455e-5 K^-1 ≈ SilicateExpansion.
constexpr double LowerMantleThermalExpansion = 1.0e-5;
constexpr double WholeBuoyancyWeight = LowerMantleThermalExpansion / petrology::LithosphereExpansion;
constexpr double UpperBuoyancyWeight = 1.0 - WholeBuoyancyWeight;
// Exact column integral ∫_a^1 f_b(x) dx = (2/3) * (w_whole*(1 - a) + w_upper*(1 - x_i))
// for the two parabolic buoyancy shells in buoyancyProfile(x).
constexpr double BuoyancyColumnIntegral =
    WholeBuoyancyWeight * (2.0 / 3.0) * (1.0 - InnerRadius)
  + UpperBuoyancyWeight * (2.0 / 3.0) * (1.0 - ViscosityInterface);
static_assert(0.0 < InnerRadius && InnerRadius < ViscosityInterface && ViscosityInterface < ChannelBase && ChannelBase < 1.0);

struct RadialSample {
    double value{};
    double slope{};
    double curvature{};
    double jerk{};
};

RadialSample powerSample(double x, double exponent, double reference) {
    const double value = core::exact::pow(x / reference, exponent);
    const double slope = exponent * value / x;
    const double curvature = (exponent - 1.0) * slope / x;
    return {value, slope, curvature, (exponent - 2.0) * curvature / x};
}

RadialSample particularModeSample(double x, double eigenvalue, double baseRadius, double weightScale) {
    // Solves D_l² p = -weightScale * 4(x-x0)(1-x)/((1-x0)² x) analytically.
    const double depth = 1.0 - baseRadius;
    const double scale = weightScale * 4.0 / (depth * depth);
    const std::array rhs{scale * baseRadius, -scale * (1.0 + baseRadius), scale};
    RadialSample sample;
    for (int i = 0; i < int(rhs.size()); ++i) {
        const double n = 3.0 + i;
        const double a = n * (n + 1.0) - eigenvalue;
        const double b = (n - 2.0) * (n - 1.0) - eigenvalue;
        double denominator = a * b;
        auto term = powerSample(x, n, 1.0);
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

RadialSample particularLayer1(double x, double eigenvalue) {
    return particularModeSample(x, eigenvalue, InnerRadius, WholeBuoyancyWeight / LowerViscosityRatio);
}

RadialSample particularLayer2(double x, double eigenvalue) {
    const auto whole = particularModeSample(x, eigenvalue, InnerRadius, WholeBuoyancyWeight);
    const auto upper = particularModeSample(x, eigenvalue, ViscosityInterface, UpperBuoyancyWeight);
    return {whole.value + upper.value, whole.slope + upper.slope,
            whole.curvature + upper.curvature, whole.jerk + upper.jerk};
}

double buoyancyProfile(double x) {
    constexpr double wholeSpan = 1.0 - InnerRadius;
    constexpr double upperSpan = 1.0 - ViscosityInterface;
    double fb = WholeBuoyancyWeight * 4.0 * (x - InnerRadius) * (1.0 - x) / (wholeSpan * wholeSpan);
    if (x >= ViscosityInterface)
        fb += UpperBuoyancyWeight * 4.0 * (x - ViscosityInterface) * (1.0 - x) / (upperSpan * upperSpan);
    return fb;
}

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

struct DegreeStokes {
    double gain{};
    double work{};
    double topoKernel{}; // H_l = -tau_rr(1) / ∫ f_b(x) dx (Hager & Richards 1989; Forte & Peltier 1987)
};

// Solves the 2-layer free-slip spherical-shell poloidal Stokes BVP (Hager 1984; Hager & Richards 1989;
// Kramer, Davies & Wilson 2021 §2.3) for arbitrary viscosity jump `viscRatio` across `interfaceRadius`
// and layer particular solutions `part1Fn`, `part2Fn`. Returns the 8 homogeneous coefficients.
template <typename Part1Fn, typename Part2Fn>
std::array<double, 8> solveTwoLayerCoefficients(int degree, double viscRatio, double interfaceRadius,
                                                const Part1Fn& part1Fn, const Part2Fn& part2Fn) {
    const double l = degree;
    const double eigenvalue = l * (l + 1.0);
    const std::array powers{l, -l - 1.0, l + 2.0, 1.0 - l};
    const std::array ref1{interfaceRadius, InnerRadius, interfaceRadius, InnerRadius};
    const std::array ref2{1.0, interfaceRadius, 1.0, interfaceRadius};

    InterfaceSystem equations{};
    // Rows 0..1: impermeable free-slip CMB (p1(a) = 0, p1''(a) = 0)
    {
        const double curvScale = InnerRadius * InnerRadius / (1.0 + eigenvalue);
        const auto part = part1Fn(InnerRadius, eigenvalue);
        for (int i = 0; i < 4; ++i) {
            const auto term = powerSample(InnerRadius, powers[i], ref1[i]);
            equations[0][i] = term.value;
            equations[1][i] = term.curvature * curvScale;
        }
        equations[0][8] = -part.value;
        equations[1][8] = -part.curvature * curvScale;
    }
    // Rows 2..3: impermeable free-slip top (p2(1) = 0, p2''(1) = 0)
    {
        const double curvScale = 1.0 / (1.0 + eigenvalue);
        const auto part = part2Fn(1.0, eigenvalue);
        for (int i = 0; i < 4; ++i) {
            const auto term = powerSample(1.0, powers[i], ref2[i]);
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
        const auto p1 = part1Fn(x, eigenvalue);
        const auto p2 = part2Fn(x, eigenvalue);
        const auto shearStress = [&](const RadialSample& s) {
            return -s.curvature + (2.0 - eigenvalue) * invX2 * s.value;
        };
        const auto normalStress = [&](const RadialSample& s) {
            return x * s.jerk + 3.0 * s.curvature - 3.0 * eigenvalue * invX * s.slope
                 + 3.0 * eigenvalue * invX2 * s.value;
        };
        for (int i = 0; i < 4; ++i) {
            const auto t1 = powerSample(x, powers[i], ref1[i]);
            const auto t2 = powerSample(x, powers[i], ref2[i]);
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
template <typename Part2Fn>
double evaluateTopNormalStress(int degree, double interfaceRadius, const std::array<double, 8>& c,
                               const Part2Fn& part2Fn) {
    const double l = degree;
    const double eigenvalue = l * (l + 1.0);
    const std::array powers{l, -l - 1.0, l + 2.0, 1.0 - l};
    const std::array ref2{1.0, interfaceRadius, 1.0, interfaceRadius};
    auto top = part2Fn(1.0, eigenvalue);
    for (int i = 0; i < 4; ++i) {
        const auto term = powerSample(1.0, powers[i], ref2[i]);
        top.value += c[4 + i] * term.value;
        top.slope += c[4 + i] * term.slope;
        top.curvature += c[4 + i] * term.curvature;
        top.jerk += c[4 + i] * term.jerk;
    }
    return top.jerk + 3.0 * top.curvature - 3.0 * eigenvalue * top.slope + 3.0 * eigenvalue * top.value;
}

DegreeStokes solveDegreeStokes(int degree) {
    const double l = degree;
    const double eigenvalue = l * (l + 1.0);
    const std::array powers{l, -l - 1.0, l + 2.0, 1.0 - l};
    constexpr std::array ref1{ViscosityInterface, InnerRadius, ViscosityInterface, InnerRadius};
    constexpr std::array ref2{1.0, ViscosityInterface, 1.0, ViscosityInterface};

    const auto c = solveTwoLayerCoefficients(degree, LowerViscosityRatio, ViscosityInterface,
                                             particularLayer1, particularLayer2);

    // Tangential velocity gain -(p/x + p') at ChannelBase (in upper layer 2).
    auto channelSample = particularLayer2(ChannelBase, eigenvalue);
    for (int i = 0; i < 4; ++i) {
        const auto term = powerSample(ChannelBase, powers[i], ref2[i]);
        channelSample.value += c[4 + i] * term.value;
        channelSample.slope += c[4 + i] * term.slope;
    }
    const double gain = -(channelSample.value / ChannelBase + channelSample.slope);

    // Dimensionless surface dynamic topography admittance H_l = -tau_rr(1) / B_col.
    const double tauRRTop = evaluateTopNormalStress(degree, ViscosityInterface, c, particularLayer2);
    const double topoKernel = -tauRRTop / BuoyancyColumnIntegral;

    // 16-point Gauss-Legendre quadrature per layer for dimensionless convective work W_l.
    constexpr std::array<double, 16> glX{
        -0.989400934991649932596, -0.944575023073232576078, -0.865631202387831743880, -0.755404408355003033895,
        -0.617876244402643748447, -0.458016777657227386342, -0.281603550779258913230, -0.095012509837637440185,
         0.095012509837637440185,  0.281603550779258913230,  0.458016777657227386342,  0.617876244402643748447,
         0.755404408355003033895,  0.865631202387831743880,  0.944575023073232576078,  0.989400934991649932596
    };
    constexpr std::array<double, 16> glW{
        0.027152459411754094852, 0.062253523938647892863, 0.095158511682492784810, 0.124628971255533872052,
        0.149595988816576732081, 0.169156519395002538189, 0.182603415044923588867, 0.189450610455068496285,
        0.189450610455068496285, 0.182603415044923588867, 0.169156519395002538189, 0.149595988816576732081,
        0.124628971255533872052, 0.095158511682492784810, 0.062253523938647892863, 0.027152459411754094852
    };
    double work = 0.0;
    for (size_t q = 0; q < glX.size(); ++q) {
        {
            const double x = 0.5 * (ViscosityInterface - InnerRadius) * glX[q] + 0.5 * (ViscosityInterface + InnerRadius);
            double p = particularLayer1(x, eigenvalue).value;
            for (int i = 0; i < 4; ++i) p += c[i] * powerSample(x, powers[i], ref1[i]).value;
            work += 0.5 * (ViscosityInterface - InnerRadius) * glW[q] * buoyancyProfile(x) * (-eigenvalue * p / x);
        }
        {
            const double x = 0.5 * (1.0 - ViscosityInterface) * glX[q] + 0.5 * (1.0 + ViscosityInterface);
            double p = particularLayer2(x, eigenvalue).value;
            for (int i = 0; i < 4; ++i) p += c[4 + i] * powerSample(x, powers[i], ref2[i]).value;
            work += 0.5 * (1.0 - ViscosityInterface) * glW[q] * buoyancyProfile(x) * (-eigenvalue * p / x);
        }
    }
    return {gain, work / (1.0 - InnerRadius), topoKernel};
}

struct StokesTables {
    std::array<double, MaxDegree + 1> gains{};
    std::array<double, MaxDegree + 1> work{};
    std::array<double, MaxDegree + 1> topoKernels{};
};

const StokesTables& stokesTables() {
    static const StokesTables tables = [] {
        StokesTables t;
        for (int l = 1; l <= MaxDegree; ++l) {
            const auto solved = solveDegreeStokes(l);
            t.gains[size_t(l)] = solved.gain;
            t.work[size_t(l)] = solved.work;
            t.topoKernels[size_t(l)] = solved.topoKernel;
        }
        return t;
    }();
    return tables;
}

} // namespace

std::span<const double> mantleStokesTangentialGains() {
    return stokesTables().gains;
}

std::span<const double> mantleStokesModalWork() {
    return stokesTables().work;
}

std::span<const double> mantleStokesDynamicTopographyKernels() {
    return stokesTables().topoKernels;
}

double mantleStokesBuoyancyLayerDepthM() {
    return BuoyancyColumnIntegral * geometry::PlanetRadius;
}

double mantleStokesShellDynamicKernel(int degree, double lowerViscosityRatio, double baseRadius) {
    if (degree < 1 || degree > MaxDegree || !(lowerViscosityRatio > 0.0)
        || !(baseRadius >= InnerRadius && baseRadius < 1.0))
        return 0.0;
    const bool shallowInConstant = baseRadius > ViscosityInterface && lowerViscosityRatio == 1.0;
    const double iface = shallowInConstant ? baseRadius : ViscosityInterface;
    const bool hasLayer1Buoyancy = baseRadius < iface;
    const auto p1 = [&](double x, double ev) -> RadialSample {
        return hasLayer1Buoyancy ? particularModeSample(x, ev, baseRadius, 1.0 / lowerViscosityRatio) : RadialSample{};
    };
    const auto p2 = [&](double x, double ev) -> RadialSample {
        return particularModeSample(x, ev, baseRadius, 1.0);
    };
    const auto c = solveTwoLayerCoefficients(degree, lowerViscosityRatio, iface, p1, p2);
    const double tauRRTop = evaluateTopNormalStress(degree, iface, c, p2);
    const double colIntegral = (2.0 / 3.0) * (1.0 - baseRadius);
    return -tauRRTop / colIntegral;
}

} // namespace derivean::sim
