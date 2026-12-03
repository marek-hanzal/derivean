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

double mantleStokesShellDynamicKernel(int degree, double lowerViscosityRatio, double baseRadius) {
    if (degree < 1 || degree > StokesMaxDegree || !(lowerViscosityRatio > 0.0)
        || !(baseRadius >= StokesInnerRadius && baseRadius < 1.0))
        return 0.0;
    const bool shallowInConstant = baseRadius > StokesViscosityInterface && lowerViscosityRatio == 1.0;
    const double iface = shallowInConstant ? baseRadius : StokesViscosityInterface;
    const bool hasLayer1Buoyancy = baseRadius < iface;
    const StokesLayerForcing layer1 = hasLayer1Buoyancy
        ? StokesLayerForcing{{baseRadius, 1.0 / lowerViscosityRatio}, {}}
        : StokesLayerForcing{};
    const StokesLayerForcing layer2{{baseRadius, 1.0}, {}};
    const auto c = solveStokesTwoLayerCoefficients(degree, lowerViscosityRatio, iface, layer1, layer2);
    const double tauRRTop = evaluateStokesTopNormalStress(degree, iface, c, layer2);
    const double colIntegral = (2.0 / 3.0) * (1.0 - baseRadius);
    return -tauRRTop / colIntegral;
}

} // namespace derivean::mantle
