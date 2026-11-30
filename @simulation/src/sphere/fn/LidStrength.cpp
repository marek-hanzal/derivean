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
// 3e23 Pa s gives a ~2,500-4,000 km screening length on mature plates (Flesch et al. 2000;
// England & Molnar 1997) while keeping the thin-sheet PCG system well conditioned across L4-L6.
constexpr double MaximumViscosity = 3.0e23;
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

LidStrength conductiveLidStrength(double surfaceKelvin, double thicknessM, double friction, double strainPerSecond,
                                  double cratonShare, double damage) {
    if (thicknessM <= 0.0) return {};
    // The same invariant that sets the dislocation rate also limits the
    // stress by frictional yield (Moresi & Solomatov 1998, Eqs. 7–9, credits/planet.md).
    // Dehydrated cratonic keels strengthen creep and yield resistance (Hirth & Kohlstedt 1996; Jordan 1978).
    // Grain/fault damage weakens ductile creep (up to 100x) and brittle megathrust
    // friction/cohesion (up to 10x, down to ~0.0025 effective pore-pressured fault
    // friction; Gao & Wang 2014; Bercovici & Ricard 2014) inside one unified law.
    constexpr int Layers = 8;
    const double craton = std::clamp(cratonShare, 0.0, 1.0);
    const double dmg = std::clamp(damage, 0.0, 1.0);
    // Dehydrated cratonic interiors resist shear-damage runaway (Hirth & Kohlstedt 1996;
    // Lenardic et al. 2003): oceanic boundaries weaken by 100x creep / 90% yield, while
    // cratons retain structural coherence against gravitational spreading yet can still rift.
    const double effectiveDmg = dmg * (1.0 - 0.50 * craton);
    // Intact continental cratons obey hydrostatic Byerlee friction (~0.33 = 22x wet
    // oceanic boundary friction; Brace & Kohlstedt 1980; Kohlstedt et al. 1995;
    // England & Molnar 1997; Ghosh et al. 2009) and dehydrated olivine creep
    // (~100x stiffer; Hirth & Kohlstedt 1996), supporting 35-45 km continents
    // against gravitational spreading while mountain plateaus yield near ~60 km.
    const double creepBoost = (1.0 + 100.0 * craton) / (1.0 + 99.0 * effectiveDmg);
    const double yieldBoost = (1.0 + 21.0 * craton) * (1.0 - 0.90 * effectiveDmg);
    // Cratonic continental keels retain ~1.5e24 Pa s effective viscosity (Lenardic et al. 2003;
    // Hirth & Kohlstedt 1996) while oceanic lithosphere caps at 3.0e23 Pa s, keeping the
    // thin-sheet PCG condition number well bounded across L4-L6 meshes.
    const double localMaxViscosity = MaximumViscosity * (1.0 + 4.0 * craton);
    const double rate = std::max(MinimumStrain, strainPerSecond);
    const double factor = strainFactor(rate);
    const double frictionSpan = friction * yieldBoost * MantleDensity * Gravity * thicknessM;
    const double cohesion = CohesionPa * yieldBoost;
    const double inverseRate = 0.5 / rate;
    LidStrength integral;
    for (int layer = 0; layer < Layers; ++layer) {
        const double depthShare = (layer + 0.5) / Layers;
        const double temp = std::lerp(surfaceKelvin, PrimordialSolidusK, depthShare);
        const double eta = referenceViscosity(temp) * creepBoost;
        const double ductile = eta * factor;
        const double yield = cohesion + frictionSpan * depthShare;
        const double plastic = yield * inverseRate;
        integral.viscosityPaS += std::min({ductile, plastic, localMaxViscosity});
        if (plastic < std::min(ductile, localMaxViscosity)) {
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
