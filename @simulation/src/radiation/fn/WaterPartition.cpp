#include "radiation/fn/WaterPhase.hpp"

#include "core/fn/RootFind.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::radiation {
namespace {

constexpr double NitrogenWeightPa = 0.78e5;
constexpr double WaterMolarMass = 18.015;
constexpr double CarbonMolarMass = 44.01;
constexpr double OxygenMolarMass = 31.998;
constexpr double NitrogenMolarMass = 28.014;

double dryWeight(DryGasColumn dry) {
    return NitrogenWeightPa + dry.carbonWeightPa + dry.oxygenWeightPa;
}

double dryMolesScaledToWater(DryGasColumn dry) {
    return WaterMolarMass * (NitrogenWeightPa / NitrogenMolarMass
                            + dry.carbonWeightPa / CarbonMolarMass
                            + dry.oxygenWeightPa / OxygenMolarMass);
}

// Invert p_v = p_total x_v for the mass of a well-mixed vapor column.
// Bower et al. (2022), Eq. C1; the sum of column weights gives total pressure.
double vaporMassAt(DryGasColumn dry, double vaporPa) {
    const double b = dryWeight(dry) - vaporPa;
    const double c = vaporPa * dryMolesScaledToWater(dry);
    const double discriminant = std::sqrt(b * b + 4.0 * c);
    const double weight = b >= 0.0 ? 2.0 * c / (b + discriminant) : (discriminant - b) / 2.0;
    return weight / physics::Gravity;
}

} // namespace

GasPressures gasPressures(DryGasColumn dry, double vaporKgM2) {
    const double vaporWeight = vaporKgM2 * physics::Gravity;
    const double total = dryWeight(dry) + vaporWeight;
    const double denom = dryMolesScaledToWater(dry) + vaporWeight;
    const double ratio = denom > 0.0 ? total / denom : 1.0;
    return {total, vaporWeight * ratio, dry.carbonWeightPa * (WaterMolarMass / CarbonMolarMass) * ratio, ratio};
}

WaterPartition partitionWater(DryGasColumn dry, double kelvin, double availableKgM2, double dissolvedPerRootPa) {
    if (availableKgM2 <= 0.0) return {};
    double maxVapor = availableKgM2;
    if (kelvin < WaterCriticalKelvin) {
        const double saturation = saturatedWaterPressurePa(kelvin);
        const double vapor = vaporMassAt(dry, saturation);
        const double dissolved = dissolvedPerRootPa * std::sqrt(saturation);
        if (vapor + dissolved < availableKgM2)
            return {vapor, dissolved, availableKgM2 - vapor - dissolved};
        maxVapor = std::min(maxVapor, vapor);
    }
    if (dissolvedPerRootPa <= 0.0) return {availableKgM2, 0.0, 0.0};

    // Unsaturated equilibrium is monotone in the mass of the vapor column.
    const double weight = dryWeight(dry);
    const double moles = dryMolesScaledToWater(dry);
    const auto residual = [&](double vapor) {
        const double q = vapor * physics::Gravity;
        const double partial = q * (weight + q) / (moles + q);
        return availableKgM2 - (vapor + dissolvedPerRootPa * std::sqrt(partial));
    };
    const double vapor = core::illinoisRoot(0.0, maxVapor, availableKgM2, residual(maxVapor),
                                            residual, 48, std::max(1.0e-13 * maxVapor, 1.0e-15));
    return {vapor, availableKgM2 - vapor, 0.0};
}

MagmaVolatilePartition partitionMagmaVolatiles(double oxygenWeightPa, double kelvin,
                                              double waterKgM2, double waterPerRootPa,
                                              double carbonKgM2, double carbonPerPa) {
    waterKgM2 = std::max(0.0, waterKgM2);
    waterPerRootPa = std::max(0.0, waterPerRootPa);
    carbonKgM2 = std::max(0.0, carbonKgM2);
    if (carbonKgM2 <= 0.0 || carbonPerPa <= 0.0)
        return {partitionWater({carbonKgM2 * physics::Gravity, oxygenWeightPa}, kelvin, waterKgM2, waterPerRootPa),
                carbonKgM2, 0.0};

    const DryGasColumn background{0.0, oxygenWeightPa};
    const double dryMass = dryWeight(background) / physics::Gravity;
    const double dryEquivalentMoles = dryMolesScaledToWater(background) / physics::Gravity;
    constexpr double CarbonMolarRatio = WaterMolarMass / CarbonMolarMass;
    const bool subcritical = kelvin < WaterCriticalKelvin;
    const double saturation = subcritical ? saturatedWaterPressurePa(kelvin) : 0.0;
    const double saturatedDissolved = waterPerRootPa * std::sqrt(saturation);
    const auto partitionAt = [&](double ratio) {
        const double pressurePerMass = physics::Gravity * ratio;
        const double carbon = carbonKgM2 / (1.0 + carbonPerPa * pressurePerMass * CarbonMolarRatio);
        const double saturatedVapor = saturation / pressurePerMass;
        WaterPartition water{waterKgM2, 0.0, 0.0};
        if (subcritical && saturatedVapor + saturatedDissolved < waterKgM2) {
            water = {saturatedVapor, saturatedDissolved, waterKgM2 - saturatedVapor - saturatedDissolved};
        } else if (waterKgM2 > 0.0 && waterPerRootPa > 0.0) {
            // For unsaturated steam, m + capacity*sqrt(p_v) is the
            // available mass and p_v = g*m*ratio.
            const double a = waterPerRootPa * std::sqrt(pressurePerMass);
            const double root = (2.0 * waterKgM2) / (a + std::sqrt(a * a + 4.0 * waterKgM2));
            water.vaporKgM2 = std::min(waterKgM2, root * root);
            water.dissolvedKgM2 = waterKgM2 - water.vaporKgM2;
        }
        return MagmaVolatilePartition{water, carbon, carbonKgM2 - carbon};
    };

    // Bower et al. (2019), Appendix A, and MagmOc 2.0, Eqs. 1–3.
    // The common pressure ratio is the mean molar mass over the water
    // molar mass. Each gas column decreases at most as 1/ratio, so the
    // total weight minus ratio times the scaled moles decreases strictly.
    constexpr double Lo = 1.0;
    constexpr double Hi = 1.0 / CarbonMolarRatio;
    const auto residual = [&](double ratio) {
        const auto phase = partitionAt(ratio);
        const double vapor = phase.water.vaporKgM2;
        const double carbon = phase.carbonGasKgM2;
        const double totalMass = dryMass + vapor + carbon;
        const double equivalentMoles = dryEquivalentMoles + vapor + carbon * CarbonMolarRatio;
        return totalMass - ratio * equivalentMoles;
    };
    const double ratio = core::illinoisRoot(Lo, Hi, residual(Lo), residual(Hi), residual, 48, 1.0e-13);
    return partitionAt(ratio);
}

} // namespace derivean::radiation
