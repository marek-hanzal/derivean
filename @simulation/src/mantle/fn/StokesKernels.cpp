#include "mantle/fn/MantleStokes.hpp"

#include "mantle/fn/MantleStokesInternal.hpp"

#include <array>

namespace derivean::mantle {
namespace {

constexpr StokesLayerForcing DefaultLayer1{
    {StokesInnerRadius, StokesWholeBuoyancyWeight / StokesLowerViscosityRatio},
    {}
};
constexpr StokesLayerForcing DefaultLayer2{
    {StokesInnerRadius, StokesWholeBuoyancyWeight},
    {StokesViscosityInterface, StokesUpperBuoyancyWeight}
};

double buoyancyProfile(double x) {
    constexpr double wholeSpan = 1.0 - StokesInnerRadius;
    constexpr double upperSpan = 1.0 - StokesViscosityInterface;
    double fb = StokesWholeBuoyancyWeight * 4.0 * (x - StokesInnerRadius) * (1.0 - x) / (wholeSpan * wholeSpan);
    if (x >= StokesViscosityInterface)
        fb += StokesUpperBuoyancyWeight * 4.0 * (x - StokesViscosityInterface) * (1.0 - x) / (upperSpan * upperSpan);
    return fb;
}

struct DegreeStokes {
    double gain{};
    double work{};
    double topoKernel{}; // H_l = -tau_rr(1) / ∫ f_b(x) dx (Hager & Richards 1989; Forte & Peltier 1987)
};

DegreeStokes solveDegreeStokes(int degree) {
    const double l = degree;
    const double eigenvalue = l * (l + 1.0);
    const std::array powers{l, -l - 1.0, l + 2.0, 1.0 - l};
    constexpr std::array ref1{StokesViscosityInterface, StokesInnerRadius, StokesViscosityInterface, StokesInnerRadius};
    constexpr std::array ref2{1.0, StokesViscosityInterface, 1.0, StokesViscosityInterface};

    const auto c = solveStokesTwoLayerCoefficients(degree, StokesLowerViscosityRatio, StokesViscosityInterface,
                                                   DefaultLayer1, DefaultLayer2);

    // Tangential velocity gain -(p/x + p') at StokesChannelBase (in upper layer 2).
    auto channelSample = evaluateStokesLayerForcing(DefaultLayer2, StokesChannelBase, eigenvalue);
    for (int i = 0; i < 4; ++i) {
        const auto term = stokesPowerSample(StokesChannelBase, powers[i], ref2[i]);
        channelSample.value += c[4 + i] * term.value;
        channelSample.slope += c[4 + i] * term.slope;
    }
    const double gain = -(channelSample.value / StokesChannelBase + channelSample.slope);

    // Dimensionless surface dynamic topography admittance H_l = -tau_rr(1) / B_col.
    const double tauRRTop = evaluateStokesTopNormalStress(degree, StokesViscosityInterface, c, DefaultLayer2);
    const double topoKernel = -tauRRTop / StokesBuoyancyColumnIntegral;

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
            const double x = 0.5 * (StokesViscosityInterface - StokesInnerRadius) * glX[q]
                           + 0.5 * (StokesViscosityInterface + StokesInnerRadius);
            double p = evaluateStokesLayerForcing(DefaultLayer1, x, eigenvalue).value;
            for (int i = 0; i < 4; ++i) p += c[i] * stokesPowerSample(x, powers[i], ref1[i]).value;
            work += 0.5 * (StokesViscosityInterface - StokesInnerRadius) * glW[q] * buoyancyProfile(x) * (-eigenvalue * p / x);
        }
        {
            const double x = 0.5 * (1.0 - StokesViscosityInterface) * glX[q] + 0.5 * (1.0 + StokesViscosityInterface);
            double p = evaluateStokesLayerForcing(DefaultLayer2, x, eigenvalue).value;
            for (int i = 0; i < 4; ++i) p += c[4 + i] * stokesPowerSample(x, powers[i], ref2[i]).value;
            work += 0.5 * (1.0 - StokesViscosityInterface) * glW[q] * buoyancyProfile(x) * (-eigenvalue * p / x);
        }
    }
    return {gain, work / (1.0 - StokesInnerRadius), topoKernel};
}

struct StokesTables {
    std::array<double, StokesMaxDegree + 1> gains{};
    std::array<double, StokesMaxDegree + 1> work{};
    std::array<double, StokesMaxDegree + 1> topoKernels{};
};

const StokesTables& stokesTables() {
    static const StokesTables tables = [] {
        StokesTables t;
        for (int l = 1; l <= StokesMaxDegree; ++l) {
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
    return StokesBuoyancyColumnIntegral * geometry::PlanetRadius;
}

namespace {

double solveStokesThreeLayerTopStress(int degree, double rMid1, double rMid2,
                                      double eta1, double eta2, double eta3,
                                      const StokesLayerForcing& f1, const StokesLayerForcing& f2,
                                      const StokesLayerForcing& f3) {
    const double l = degree, eig = l * (l + 1.0);
    const std::array powers{l, -l - 1.0, l + 2.0, 1.0 - l};
    const std::array<std::array<double, 4>, 3> refs{{
        {rMid1, StokesInnerRadius, rMid1, StokesInnerRadius},
        {rMid2, rMid1, rMid2, rMid1},
        {1.0, rMid2, 1.0, rMid2},
    }};
    std::array<std::array<double, 13>, 12> eq{};
    const auto shear = [&](double x, const StokesRadialSample& s) {
        return -s.curvature + (2.0 - eig) * s.value / (x * x);
    };
    const auto normal = [&](double x, const StokesRadialSample& s) {
        return x * s.jerk + 3.0 * s.curvature - 3.0 * eig * s.slope / x + 3.0 * eig * s.value / (x * x);
    };
    // Rows 0..1: CMB free-slip (p1 = p1'' = 0); Rows 2..3: surface free-slip (p3 = p3'' = 0).
    const double a = StokesInnerRadius, cA = a * a / (1.0 + eig), cTop = 1.0 / (1.0 + eig);
    const auto pA = evaluateStokesLayerForcing(f1, a, eig);
    const auto pTop = evaluateStokesLayerForcing(f3, 1.0, eig);
    for (int i = 0; i < 4; ++i) {
        const auto tA = stokesPowerSample(a, powers[i], refs[0][i]);
        eq[0][i] = tA.value; eq[1][i] = tA.curvature * cA;
        const auto tT = stokesPowerSample(1.0, powers[i], refs[2][i]);
        eq[2][8 + i] = tT.value; eq[3][8 + i] = tT.curvature * cTop;
    }
    eq[0][12] = -pA.value; eq[1][12] = -pA.curvature * cA;
    eq[2][12] = -pTop.value; eq[3][12] = -pTop.curvature * cTop;
    const auto addInterface = [&](int row, double x, int lA, double eA, const StokesLayerForcing& fA,
                                  int lB, double eB, const StokesLayerForcing& fB) {
        const double cs = x * x / (1.0 + eig);
        const auto pLo = evaluateStokesLayerForcing(fA, x, eig);
        const auto pHi = evaluateStokesLayerForcing(fB, x, eig);
        for (int i = 0; i < 4; ++i) {
            const auto tLo = stokesPowerSample(x, powers[i], refs[size_t(lA)][i]);
            const auto tHi = stokesPowerSample(x, powers[i], refs[size_t(lB)][i]);
            eq[size_t(row)][size_t(4 * lA + i)] = tLo.value;
            eq[size_t(row)][size_t(4 * lB + i)] = -tHi.value;
            eq[size_t(row + 1)][size_t(4 * lA + i)] = x * tLo.slope;
            eq[size_t(row + 1)][size_t(4 * lB + i)] = -x * tHi.slope;
            eq[size_t(row + 2)][size_t(4 * lA + i)] = eA * shear(x, tLo) * cs;
            eq[size_t(row + 2)][size_t(4 * lB + i)] = -eB * shear(x, tHi) * cs;
            eq[size_t(row + 3)][size_t(4 * lA + i)] = eA * normal(x, tLo) * cs;
            eq[size_t(row + 3)][size_t(4 * lB + i)] = -eB * normal(x, tHi) * cs;
        }
        eq[size_t(row)][12] = pHi.value - pLo.value;
        eq[size_t(row + 1)][12] = x * (pHi.slope - pLo.slope);
        eq[size_t(row + 2)][12] = (eB * shear(x, pHi) - eA * shear(x, pLo)) * cs;
        eq[size_t(row + 3)][12] = (eB * normal(x, pHi) - eA * normal(x, pLo)) * cs;
    };
    addInterface(4, rMid1, 0, eta1, f1, 1, eta2, f2);
    addInterface(8, rMid2, 1, eta2, f2, 2, eta3, f3);
    for (int col = 0; col < 12; ++col) {
        int pivot = col;
        double best = std::abs(eq[size_t(col)][size_t(col)]);
        for (int r = col + 1; r < 12; ++r)
            if (double v = std::abs(eq[size_t(r)][size_t(col)]); v > best) { best = v; pivot = r; }
        if (pivot != col) std::swap(eq[size_t(col)], eq[size_t(pivot)]);
        const double inv = 1.0 / eq[size_t(col)][size_t(col)];
        for (int r = col + 1; r < 12; ++r) {
            const double fac = eq[size_t(r)][size_t(col)] * inv;
            if (fac == 0.0) continue;
            for (int c = col; c <= 12; ++c) eq[size_t(r)][size_t(c)] -= fac * eq[size_t(col)][size_t(c)];
        }
    }
    std::array<double, 12> sol{};
    for (int r = 11; r >= 0; --r) {
        double rhs = eq[size_t(r)][12];
        for (int c = r + 1; c < 12; ++c) rhs -= eq[size_t(r)][size_t(c)] * sol[size_t(c)];
        sol[size_t(r)] = rhs / eq[size_t(r)][size_t(r)];
    }
    auto top = pTop;
    for (int i = 0; i < 4; ++i) {
        const auto t = stokesPowerSample(1.0, powers[i], refs[2][i]);
        top.value += sol[8 + size_t(i)] * t.value;
        top.slope += sol[8 + size_t(i)] * t.slope;
        top.curvature += sol[8 + size_t(i)] * t.curvature;
        top.jerk += sol[8 + size_t(i)] * t.jerk;
    }
    return eta3 * normal(1.0, top);
}

} // namespace

double mantleStokesShellDynamicKernel(int degree, double lowerViscosityRatio, double baseRadius) {
    if (degree < 1 || degree > StokesMaxDegree || !(lowerViscosityRatio > 0.0)
        || !(baseRadius >= StokesInnerRadius && baseRadius < 1.0))
        return 0.0;
    const double colIntegral = (2.0 / 3.0) * (1.0 - baseRadius);
    if (lowerViscosityRatio == 1.0 && baseRadius > StokesInnerRadius) {
        const StokesLayerForcing layer2{{baseRadius, 1.0}, {}};
        const auto c = solveStokesTwoLayerCoefficients(degree, 1.0, baseRadius, {}, layer2);
        return -evaluateStokesTopNormalStress(degree, baseRadius, c, layer2) / colIntegral;
    }
    if (baseRadius == StokesInnerRadius || baseRadius == StokesViscosityInterface) {
        const StokesLayerForcing layer1 = baseRadius < StokesViscosityInterface
            ? StokesLayerForcing{{baseRadius, 1.0 / lowerViscosityRatio}, {}} : StokesLayerForcing{};
        const StokesLayerForcing layer2{{baseRadius, 1.0}, {}};
        const auto c = solveStokesTwoLayerCoefficients(degree, lowerViscosityRatio, StokesViscosityInterface, layer1, layer2);
        return -evaluateStokesTopNormalStress(degree, StokesViscosityInterface, c, layer2) / colIntegral;
    }
    // Interior baseRadius with viscosity jump: exact 3-layer split ensures zero buoyancy below baseRadius.
    if (baseRadius < StokesViscosityInterface) {
        const StokesLayerForcing f2{{baseRadius, 1.0 / lowerViscosityRatio}, {}};
        const StokesLayerForcing f3{{baseRadius, 1.0}, {}};
        return -solveStokesThreeLayerTopStress(degree, baseRadius, StokesViscosityInterface,
                                               lowerViscosityRatio, lowerViscosityRatio, 1.0, {}, f2, f3) / colIntegral;
    }
    const StokesLayerForcing f3{{baseRadius, 1.0}, {}};
    return -solveStokesThreeLayerTopStress(degree, StokesViscosityInterface, baseRadius,
                                           lowerViscosityRatio, 1.0, 1.0, {}, {}, f3) / colIntegral;
}

} // namespace derivean::mantle
