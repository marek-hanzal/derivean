#include "petrology/fn/MagmaticWater.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::petrology {
namespace {

double basaltWaterSaturation(double pressurePa) {
    // Shishkina et al. (2010), Fig. 5a, credits/planet.md. At 1250 °C and
    // 50–500 MPa the fit gives 0.2351 P^0.5758 wet mass percent in tholeiite.
    constexpr double MinimumMPa = 50.0;
    constexpr double MaximumMPa = 500.0;
    constexpr double Coefficient = 0.002351;
    constexpr double Exponent = 0.5758;
    const double pressureMPa = pressurePa * 1e-6;
    if (pressureMPa < MinimumMPa) {
        // The dilute hydroxyl and molecular terms scale as sqrt(P) and P.
        // Match the basalt fit in value and slope at 50 MPa. Stolper (1982).
        static const double atMinimum = Coefficient * core::exact::pow(MinimumMPa, Exponent);
        constexpr double HydroxylShare = 2.0 * (1.0 - Exponent);
        const double pressureRatio = pressureMPa / MinimumMPa;
        return atMinimum * (HydroxylShare * std::sqrt(pressureRatio) + (1.0 - HydroxylShare) * pressureRatio);
    }
    if (pressureMPa <= MaximumMPa) return Coefficient * core::approx::pow(pressureMPa, Exponent);

    // Continue with Katz et al. (2003), Eq. 17, joined at 500 MPa. Hold the
    // 2 GPa endpoint where their constraints on saturation become indirect.
    const double pressureGPa = std::min(2.0, pressurePa * 1e-9);
    static const double atMaximum = Coefficient * core::exact::pow(MaximumMPa, Exponent);
    static const double katzAtJoin = 0.12 * core::exact::pow(0.5, 0.6) + 0.005;
    return atMaximum + (0.12 * core::approx::pow(pressureGPa, 0.6) + 0.01 * pressureGPa - katzAtJoin);
}

double dryMassEquivalent(double silicateKg) {
    return std::isfinite(silicateKg) ? std::max(0.0, silicateKg) / physics::LiquidEquivalentDensity : 0.0;
}

} // namespace

double batchMeltWaterFraction(double meltFraction) {
    // Katz et al. (2003), Eq. 18 and Table 2. Multiply the melt concentration
    // by the melt mass fraction to get the water extracted from the parcel.
    constexpr double PeridotiteWaterPartition = 0.01;
    if (!(meltFraction > 0.0)) return 0.0;
    const double melt = std::min(1.0, meltFraction);
    return melt / (melt + PeridotiteWaterPartition * (1.0 - melt));
}

MagmaticWaterPartition partitionMagmaticWater(double waterM3, double moltenKg, double crystallineKg,
                                              double pressurePa, double crystalPartition,
                                              bool silicic) {
    if (!(waterM3 > 0.0) || !std::isfinite(waterM3)) return {};
    if (!(pressurePa > 0.0)) return {.fluid = waterM3};

    const double molten = dryMassEquivalent(moltenKg);
    const double crystalline = dryMassEquivalent(crystallineKg);
    const double partition = std::min(1.0, std::max(0.0, crystalPartition));
    // Rhyolitic/granitic melts dissolve ~1.35x more H2O than tholeiitic basalt at
    // upper/mid-crustal pressures (Newman & Lowenstern 2002, VolatileCalc; credits/planet.md).
    const double baseSat = basaltWaterSaturation(pressurePa);
    const double meltSaturation = silicic ? std::min(0.20, 1.35 * baseSat) : baseSat;
    const double rockSaturation = partition * meltSaturation;
    const double meltCapacity = molten * (meltSaturation / (1.0 - meltSaturation));
    const double rockCapacity = crystalline * (rockSaturation / (1.0 - rockSaturation));
    if (waterM3 >= meltCapacity + rockCapacity || meltCapacity == 0.0 || rockCapacity == 0.0) {
        const double melt = std::min(waterM3, meltCapacity);
        const double rock = std::min(waterM3 - melt, rockCapacity);
        return {melt, rock, (waterM3 - melt) - rock};
    }

    // For a wet melt mass fraction x, dissolved water per dry kg is x/(1−x).
    // Rock has mass fraction D*x. Solve the two capacities' sum for x using
    // the smaller quadratic root, normalized by dry carrier equivalent.
    const double carrier = molten + partition * crystalline;
    const double relativeWater = waterM3 / carrier;
    const double quadratic = partition * (molten + crystalline) / carrier + partition * relativeWater;
    const double linear = 1.0 + (1.0 + partition) * relativeWater;
    const double discriminant = linear * linear - 4.0 * quadratic * relativeWater;
    const double meltConcentration = 2.0 * relativeWater / (linear + std::sqrt(discriminant));
    const double rockConcentration = partition * meltConcentration;
    const double melt = molten * (meltConcentration / (1.0 - meltConcentration));
    const double rock = crystalline * (rockConcentration / (1.0 - rockConcentration));
    // Subtraction goes to the larger stock to preserve the smaller one.
    if (melt <= rock) return {melt, waterM3 - melt, 0.0};
    return {waterM3 - rock, rock, 0.0};
}

} // namespace derivean::petrology
