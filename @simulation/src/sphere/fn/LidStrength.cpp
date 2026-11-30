#include "sphere/fn/LidStrength.hpp"

#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/PlanetHeat.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::sim {
namespace {

constexpr double CohesionPa = 5.0e6;
constexpr double ReferenceStrain = 1.0e-15;
constexpr double MinimumStrain = 1.0e-18;
constexpr double MaximumViscosity = 1.0e25;
constexpr double StressExponent = 3.5;
constexpr double StrainExponent = 1.0 / StressExponent - 1.0;

double referenceViscosity(double kelvin) {
    // Olivine dislocation creep at the reference strain rate. The temperature
    // exponent is E/n (Hunter & Watts 2016, Table 3, credits/planet.md).
    constexpr double activationKelvin = 530'000.0 / (StressExponent * 8.314462618);
    constexpr double referenceKelvin = 1250.0;
    constexpr int ColdK = 200, HotK = 1900, StepK = 2;
    static const auto table = [] {
        std::array<double, (HotK - ColdK) / StepK + 1> result{};
        for (size_t i = 0; i < result.size(); ++i) {
            const double t = ColdK + double(i) * StepK;
            result[i] = LithosphereViscosity * exact::exp(activationKelvin * (1.0 / t - 1.0 / referenceKelvin));
        }
        return result;
    }();
    const double bin = (std::clamp(kelvin, double(ColdK), double(HotK)) - ColdK) / StepK;
    const size_t i = std::min(size_t(bin), table.size() - 2);
    return std::lerp(table[i], table[i + 1], bin - double(i));
}

double strainFactor(double rate) {
    // Separate the binary exponent from the significand. One small table
    // spans the strain range resolved by a geological sheet solve.
    constexpr int Octaves = 24;
    constexpr int Intervals = 32;
    constexpr double tableRange = double(1u << Octaves);
    const double reduced = rate / MinimumStrain;
    if (reduced >= tableRange) return exact::pow(rate / ReferenceStrain, StrainExponent);
    struct Table {
        std::array<double, Octaves> exponent;
        std::array<double, Intervals + 1> mantissa;
    };
    static const Table table = [] {
        Table result;
        for (int i = 0; i < Octaves; ++i)
            result.exponent[i] = exact::pow(std::ldexp(MinimumStrain / ReferenceStrain, i), StrainExponent);
        for (int i = 0; i <= Intervals; ++i)
            result.mantissa[i] = exact::pow(1.0 + double(i) / Intervals, StrainExponent);
        return result;
    }();
    int exponent;
    const double position = (2.0 * std::frexp(reduced, &exponent) - 1.0) * Intervals;
    const int interval = std::min(int(position), Intervals - 1);
    return table.exponent[exponent - 1] * std::lerp(table.mantissa[interval], table.mantissa[interval + 1], position - interval);
}

} // namespace

LidStrength conductiveLidStrength(double surfaceKelvin, double thicknessM, double friction, double strainPerSecond) {
    if (thicknessM <= 0.0) return {};
    // The same invariant that sets the dislocation rate also limits the
    // stress by frictional yield (Moresi & Solomatov 1998, Eqs. 7–9, credits/planet.md).
    // The viscosity ceiling and rate floor regularize the nearly rigid limit.
    constexpr int Layers = 8;
    const double rate = std::max(MinimumStrain, strainPerSecond);
    const double factor = strainFactor(rate);
    const double frictionSpan = friction * MantleDensity * Gravity * thicknessM;
    const double inverseRate = 0.5 / rate;
    LidStrength integral;
    for (int layer = 0; layer < Layers; ++layer) {
        const double depthShare = (layer + 0.5) / Layers;
        const double temp = std::lerp(surfaceKelvin, PrimordialSolidusK, depthShare);
        const double eta = referenceViscosity(temp);
        const double ductile = eta * factor;
        const double yield = CohesionPa + frictionSpan * depthShare;
        const double plastic = yield * inverseRate;
        integral.viscosityPaS += std::min({ductile, plastic, MaximumViscosity});
        if (plastic < std::min(ductile, MaximumViscosity)) {
            // Invert tau = 2 eta_ref e_ref (e_dot/e_ref)^(1/n).
            // Only deformation in excess of creep at the yield stress damages rock.
            const double ratio = yield / (2.0 * eta * ReferenceStrain);
            const double atYield = ReferenceStrain * ratio * ratio * ratio * std::sqrt(ratio);
            integral.plasticStrainPerSecond += std::max(0.0, strainPerSecond - atYield);
        }
    }
    return {integral.viscosityPaS / Layers, integral.plasticStrainPerSecond / Layers};
}

double basalLidViscosity() {
    return referenceViscosity(PrimordialSolidusK);
}

double lidDamageRecoveryPerYear(double surfaceKelvin) {
    // Bercovici & Ricard (2014), Methods, credits/planet.md. The column's
    // scalar damage uses the mid-lid temperature and grain-growth activation.
    constexpr double activationKelvin = 300'000.0 / 8.314462618;
    constexpr double referenceMidpointK = 0.5 * (288.0 + PrimordialSolidusK);
    constexpr double referenceTimeYears = 160.0 * Myr;
    const double midpointK = 0.5 * (std::max(surfaceKelvin, 0.0) + PrimordialSolidusK);
    return exact::exp(activationKelvin * (1.0 / referenceMidpointK - 1.0 / midpointK)) / referenceTimeYears;
}

} // namespace derivean::sim
