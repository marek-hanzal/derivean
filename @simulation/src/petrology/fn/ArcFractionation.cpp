#include "petrology/fn/ArcFractionation.hpp"

#include <cmath>

namespace derivean::petrology {
namespace {

constexpr double UpperCrustPressurePa = 0.4e9;
constexpr double MidCrustPressurePa = 0.7e9;
constexpr double DeepCrustPressurePa = 1.0e9;
constexpr double ZeroCelsiusK = 273.15;
constexpr double DaciteDrySilicaShare = 0.64;
constexpr double ParentWaterKg = 0.030;
constexpr double ParentDryKg = 1.0 - ParentWaterKg;

struct LabLiquid {
    double drySilicaShare{}, celsius{}, wetLiquidKg{}, waterShare{};
};

struct LabParent {
    double dryKg{}, waterKg{}, earlyDryKg{}, deepDryKg{};
};

constexpr ArcFractionation atDacite(LabLiquid warm, LabLiquid cool, LabParent parent) {
    const double position = (DaciteDrySilicaShare - warm.drySilicaShare) / (cool.drySilicaShare - warm.drySilicaShare);
    const double warmDryKg = warm.wetLiquidKg * (1.0 - warm.waterShare);
    const double coolDryKg = cool.wetLiquidKg * (1.0 - cool.waterShare);
    return {(warmDryKg + position * (coolDryKg - warmDryKg)) / parent.dryKg,
            (warm.celsius + position * (cool.celsius - warm.celsius)) + ZeroCelsiusK,
            parent.earlyDryKg / parent.dryKg, parent.waterKg / parent.dryKg, parent.deepDryKg / parent.dryKg};
}

// Nandedkar (2014), thesis §5.4.4 and Tables 5.2–5.3, credits/planet.md.
// RN28-2 at 920 °C leaves 21.8 wt% liquid with 64.0 wt% dry SiO2.
// RN23 leaves 82.0 wt% cumulative liquid before olivine gabbro begins at RN24.
constexpr ArcFractionation UpperCrust{0.218 * (1.0 - 0.0804) / ParentDryKg, 920.0 + ZeroCelsiusK,
                                      0.180 / ParentDryKg, ParentWaterKg / ParentDryKg};

// Nandedkar, Ulmer & Müntener (2014), Figure 4 and Tables 2–4, credits/planet.md.
// RN10s and RN11V2 bracket 64% dry SiO2. Table 4 gives silica and dry oxide totals.
// RN7 leaves 60.2 wt% cumulative liquid after the last clinopyroxenite draw.
constexpr ArcFractionation MidCrust = atDacite({57.38 / 90.77, 950.0, 0.353, 0.078},
                                               {58.55 / 89.77, 920.0, 0.321, 0.087},
                                               {ParentDryKg, ParentWaterKg, 0.398});

// Ulmer, Kaegi & Müntener (2018), Table 2, Table 4 and Starting materials,
// credits/planet.md. Normalize all deep products to the less primitive RC156
// feed by excluding the preceding 15% dry, anhydrous olivine draw from RC158c.
// PU1063 and PU1065 bracket the same silica target. rk58 precedes amphibole.
// The loaded 2.60 wt% H2O is from Müntener & Ulmer (2006), Table 1.
constexpr double DeepWaterKg = 0.026;
constexpr double DeepDryKg = 1.0 - DeepWaterKg;
constexpr double PriorOlivineKg = 0.15 * DeepDryKg;
constexpr double DeepEarlyKg = 0.617 - PriorOlivineKg;
constexpr ArcFractionation DeepCrust = atDacite({54.23 / 86.56, 900.0, 0.249, 0.084},
                                                {58.74 / 88.75, 850.0, 0.225, 0.093},
                                                {DeepDryKg - PriorOlivineKg, DeepWaterKg, DeepEarlyKg, DeepEarlyKg});

} // namespace

ArcFractionation arcFractionation(double pressurePa) {
    if (!(pressurePa >= UpperCrustPressurePa && pressurePa <= DeepCrustPressurePa)) return {};

    const bool upper = pressurePa <= MidCrustPressurePa;
    const auto& low = upper ? UpperCrust : MidCrust;
    const auto& high = upper ? MidCrust : DeepCrust;
    const double lowPa = upper ? UpperCrustPressurePa : MidCrustPressurePa;
    const double highPa = upper ? MidCrustPressurePa : DeepCrustPressurePa;
    const double position = (pressurePa - lowPa) / (highPa - lowPa);
    return {std::fma(position, high.liquidShare - low.liquidShare, low.liquidShare),
            std::fma(position, high.extractKelvin - low.extractKelvin, low.extractKelvin),
            std::fma(position, high.earlyCumulateShare - low.earlyCumulateShare, low.earlyCumulateShare),
            std::fma(position, high.waterPerDryMass - low.waterPerDryMass, low.waterPerDryMass),
            std::fma(position, high.deepCumulateShare - low.deepCumulateShare, low.deepCumulateShare)};
}

} // namespace derivean::petrology
