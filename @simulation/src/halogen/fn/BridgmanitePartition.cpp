#include "halogen/fn/BridgmanitePartition.hpp"

#include "chemistry/constant/StandardState.hpp"

#include <array>
#include <cmath>
#include <utility>

namespace derivean::simulation::halogen {
namespace {

bool supportedCrystal(const BridgmaniteMelt& mixture) noexcept {
    // Convex hull of the measured Al and Si occupancies in Yang et al. (2023), Fig. 4, rows 6, 10, 7, 8.
    // In particular, the low-Al bridgmanite in Kuwahara et al. (2019) has very different partitioning.
    constexpr std::array<std::pair<double, double>, 4> boundary{
        {{.35175, .79285}, {.36523, .79777}, {.29623, .84411}, {.31922, .81069}}};
    auto [aluminium, silicon] = boundary.back();
    for (const auto& [nextAluminium, nextSilicon] : boundary) {
        const double orientation =
            (aluminium - mixture.aluminiumPerFormula) * (nextSilicon - mixture.siliconPerFormula) -
            (silicon - mixture.siliconPerFormula) * (nextAluminium - mixture.aluminiumPerFormula);
        if (!(orientation >= 0.)) {
            return false;
        }
        aluminium = nextAluminium;
        silicon = nextSilicon;
    }
    return true;
}

std::optional<double> logarithmicRatio(chemistry::Element element, double pressurePascals) noexcept {
    // Yang et al. (2023), Fig. 3. Interpolate the reduced transfer potential at fixed temperature.
    // The chlorine entries at 37 and 55 GPa are detection ceilings. Reserve interior runs for validation.
    if (element == chemistry::fluorine && pressurePascals >= 37.e9 && pressurePascals <= 54.e9) {
        return std::lerp(std::log(.16), std::log(.12), (pressurePascals - 37.e9) / 17.e9);
    }
    if (element == chemistry::chlorine && pressurePascals >= 33.e9 && pressurePascals <= 54.e9) {
        return pressurePascals <= 40.e9 ? std::lerp(std::log(.016), std::log(.007), (pressurePascals - 33.e9) / 7.e9)
                                        : std::lerp(std::log(.007), std::log(.017), (pressurePascals - 40.e9) / 14.e9);
    }
    return {};
}

} // namespace

std::optional<PartitionLaw> bridgmanitePartition(chemistry::Element element, const BridgmaniteMelt& mixture) noexcept {
    if (!(mixture.temperatureKelvin >= 4000. && mixture.temperatureKelvin <= 4500. && supportedCrystal(mixture))) {
        return {};
    }
    const auto logarithm = logarithmicRatio(element, mixture.pressurePascals);
    if (!logarithm) {
        return {};
    }
    // IUPAC S05915. An effective standard-state difference at this composition. Absolute formation
    // enthalpy and the temperature derivative of the partition coefficient are not resolved by these runs.
    return PartitionLaw{element, mixture.temperatureKelvin, std::exp(*logarithm),
                        -chemistry::gasConstantJoulesPerMoleKelvin * mixture.temperatureKelvin * *logarithm};
}

std::optional<double> moleFractionTransferGibbsJoulesPerMole(const PartitionLaw& law, double solidMeanKilogramsPerMole,
                                                             double meltMeanKilogramsPerMole) noexcept {
    if (!(solidMeanKilogramsPerMole > 0. && meltMeanKilogramsPerMole > 0. && law.temperatureKelvin > 0.)) {
        return {};
    }
    // At equilibrium the ratio of mole fractions equals the measured concentration ratio times
    // the ratio of host mean molar masses. Different formula normalizations must cancel out.
    const double difference =
        law.transferGibbsJoulesPerMole - chemistry::gasConstantJoulesPerMoleKelvin * law.temperatureKelvin *
                                             (std::log(solidMeanKilogramsPerMole) - std::log(meltMeanKilogramsPerMole));
    if (!std::isfinite(difference)) {
        return {};
    }
    return difference;
}

std::optional<PartitionAmounts> partitionHalogen(const PartitionLaw& law, double elementKilograms,
                                                 double bridgmaniteKilograms, double silicateMeltKilograms) noexcept {
    if (!(bridgmaniteKilograms > 0. && silicateMeltKilograms > 0. && elementKilograms >= 0. &&
          std::isfinite(elementKilograms) && law.solidToMeltMassFractionRatio > 0. &&
          std::isfinite(law.transferGibbsJoulesPerMole)) ||
        (law.element != chemistry::fluorine && law.element != chemistry::chlorine)) {
        return {};
    }
    const double capacity = bridgmaniteKilograms * law.solidToMeltMassFractionRatio;
    const double total = capacity + silicateMeltKilograms;
    if (!(capacity > 0. && std::isfinite(total))) {
        return {};
    }
    // Evaluate the smaller share directly. Subtracting it from the whole conserves the local stock
    // without losing the trace in a vanishingly small coexisting phase.
    const double solid = elementKilograms * (capacity / total);
    const double melt = elementKilograms * (silicateMeltKilograms / total);
    const PartitionAmounts result = capacity < silicateMeltKilograms ? PartitionAmounts{solid, elementKilograms - solid}
                                                                     : PartitionAmounts{elementKilograms - melt, melt};
    // Reject enrichment beyond the largest phase concentrations in Yang et al., Fig. S3, NanoSIMS.
    const bool fluorine = law.element == chemistry::fluorine;
    if (result.solidKilograms / bridgmaniteKilograms > (fluorine ? 2562.097250095765 : 152.44104024765005) * 1.e-6 ||
        result.meltKilograms / silicateMeltKilograms > (fluorine ? 21311.050355920732 : 12947.840976824187) * 1.e-6 ||
        (elementKilograms > 0. && !(result.solidKilograms > 0. && result.meltKilograms > 0.))) {
        return {};
    }
    return result;
}

} // namespace derivean::simulation::halogen
