#include "SimulationTestSupport.hpp"
#include "chemistry/constant/StandardState.hpp"

#include "halogen/fn/BridgmanitePartition.hpp"
#include <cmath>
#include <format>

#include <limits>

namespace derivean::simulation::test {
namespace {

using namespace halogen;

void checkMeasurements(int& failures) {
    // Yang et al., Data of Figure3 rows 5, 6, 9. Held out from the pressure fits.
    // Use the reported host compositions (Figure4) and the centre of the reported temperature range.
    const auto check = [&](chemistry::Element element, BridgmaniteMelt sample, double observed, double uncertainty,
                           const char* description) {
        const auto law = bridgmanitePartition(element, sample);
        requireSimulationCondition(failures, law.has_value(), description);
        if (law) {
            requireSimulationNear(failures, description, law->solidToMeltMassFractionRatio, observed, 2. * uncertainty,
                                  "mass fraction ratio");
        }
    };
    check(chemistry::fluorine, {40.e9, 4250., .35175, .79285}, .12, .03, "F at 40 GPa");
    check(chemistry::fluorine, {46.e9, 4250., .35351, .79673}, .14, .01, "F at 46 GPa");
    check(chemistry::chlorine, {43.e9, 4250., .34033, .81249}, .009, .005, "Cl at 43 GPa");
    check(chemistry::chlorine, {46.e9, 4250., .35351, .79673}, .009, .006, "Cl at 46 GPa");

    // 37 GPa is an F observation and only a detection limit for chlorine.
    const BridgmaniteMelt first{37.e9, 4000., .34854, .80571};
    const auto upperLimit = bridgmanitePartition(chemistry::chlorine, first);
    requireSimulationCondition(failures, upperLimit && upperLimit->solidToMeltMassFractionRatio < .04,
                               "Chlorine below the 37 GPa detection limit");
    requireSimulationCondition(failures, !bridgmanitePartition(chemistry::chlorine, {55.e9, 4500., .29623, .84411}),
                               "A chlorine detection ceiling cannot extend the measured pressure interval");
    const BridgmaniteMelt coldEnd{33.e9, 4000., .36523, .79777};
    requireSimulationCondition(failures,
                               bridgmanitePartition(chemistry::chlorine, coldEnd) &&
                                   !bridgmanitePartition(chemistry::fluorine, coldEnd),
                               "No fluorine datum at 33 GPa");
    requireSimulationCondition(failures,
                               !bridgmanitePartition(chemistry::fluorine, {40.e9, 4000., .0868, .90986}) &&
                                   !bridgmanitePartition(chemistry::chlorine, {40.e9, 4000., .36523, .84411}),
                               "Reject Kuwahara low-aluminium composition and unsupported site combinations");
    requireSimulationCondition(failures,
                               !bridgmanitePartition(chemistry::fluorine, {40.e9, 3999., .35175, .79285}) &&
                                   !bridgmanitePartition(chemistry::chlorine, {40.e9, 4501., .35175, .79285}) &&
                                   !bridgmanitePartition(chemistry::oxygen, first),
                               "Reject temperature extrapolation and other elements");
}

void checkTemperatureSensitivity(int& failures) {
    // At 46 GPa compare fixed D with fixed effective transfer potential at 4250 K.
    // These are alternative assumptions about temperature, not observed derivatives.
    const auto check = [&](chemistry::Element element, double temperatureKelvin, double expectedRelativeChange) {
        const auto reference = bridgmanitePartition(element, {46.e9, 4250., .35351, .79673});
        const auto law = bridgmanitePartition(element, {46.e9, temperatureKelvin, .35351, .79673});
        const auto description = std::format("{} melt sensitivity at 46 GPa, {} K",
                                             element == chemistry::fluorine ? "F" : "Cl", temperatureKelvin);
        requireSimulationCondition(failures, reference && law, description.c_str());
        if (!reference || !law) {
            return;
        }
        const double ratio = std::exp(-reference->transferGibbsJoulesPerMole /
                                      (chemistry::gasConstantJoulesPerMoleKelvin * temperatureKelvin));
        const PartitionLaw fixedPotential{element, temperatureKelvin, ratio, reference->transferGibbsJoulesPerMole};
        const auto baseline = partitionHalogen(*law, 1.e-6, .9, .1);
        const auto alternative = partitionHalogen(fixedPotential, 1.e-6, .9, .1);
        requireSimulationCondition(failures, baseline && alternative, description.c_str());
        if (!baseline || !alternative) {
            return;
        }
        requireSimulationNear(failures, description.c_str(), alternative->meltKilograms / baseline->meltKilograms - 1.,
                              expectedRelativeChange, 1.e-12, "relative change");
    };
    check(chemistry::fluorine, 4000., .06895246237224);
    check(chemistry::fluorine, 4500., -.06055305436063);
    check(chemistry::chlorine, 4000., .02145991048663);
    check(chemistry::chlorine, 4500., -.02387262300409);
}

void checkTransfer(int& failures) {
    const auto measured = bridgmanitePartition(chemistry::fluorine, {37.e9, 4000., .34854, .80571});
    requireSimulationCondition(failures, measured.has_value(), "F at 37 GPa and 4000 K requires a partition law");
    if (!measured) {
        return;
    }
    const auto& law = *measured;
    // Independently computed with decimal arithmetic for the measured ratio 0.16.
    requireSimulationNear(failures, "Melt to crystal transfer", law.transferGibbsJoulesPerMole, 60947.72030022349,
                          1.e-9, "J/mol");
    requireSimulationNear(
        failures, "Molar basis for a twofold host molar mass ratio",
        moleFractionTransferGibbsJoulesPerMole(law, .1, .05).value_or(std::numeric_limits<double>::quiet_NaN()),
        37895.13501364757, 1.e-9, "J/mol");
    requireSimulationCondition(failures, !moleFractionTransferGibbsJoulesPerMole(law, .1, 0.),
                               "Both host molar masses are necessary");
    const auto split = partitionHalogen(law, 17.5e-6, .9, .1);
    requireSimulationCondition(failures, split.has_value(), "17.5 mg F, 900 g solid, 100 g melt");
    if (!split) {
        return;
    }
    requireSimulationNear(failures, "17.5 mg F, 900 g bridgmanite", split->solidKilograms, 1.0327868852459016e-5,
                          1.e-20, "kg");
    requireSimulationNear(failures, "17.5 mg F, 100 g melt", split->meltKilograms, 7.1721311475409836e-6, 1.e-20, "kg");
    for (double fraction : {1.e-22, .1, .9}) {
        const auto part = partitionHalogen(law, 1.e-6, fraction, 1. - fraction);
        requireSimulationCondition(failures, part.has_value(), "1 mg F, finite solid and liquid masses");
        if (!part) {
            return;
        }
        requireSimulationNear(failures, "Finite F stock", part->solidKilograms + part->meltKilograms, 1.e-6, 1.e-21,
                              "kg");
        requireSimulationNear(failures, "Concentration ratio at equilibrium",
                              (part->solidKilograms / fraction) / (part->meltKilograms / (1. - fraction)), .16, 2.e-16,
                              "ratio");
    }
    const auto trace = partitionHalogen(law, 1.e-6, 1., 1.e-22);
    requireSimulationCondition(failures, trace.has_value(), "1 mg F, vanishing melt");
    if (!trace) {
        return;
    }
    requireSimulationNear(failures, "Vanishing melt", trace->meltKilograms, 6.25e-28, 1.e-42, "kg");
    requireSimulationCondition(failures,
                               !partitionHalogen(law, 1.e-6, 0., 1.) && !partitionHalogen(law, 1.e-6, 1., 0.) &&
                                   !partitionHalogen(law, 1., .9, .1) &&
                                   !partitionHalogen(law, std::numeric_limits<double>::quiet_NaN(), 1., 1.),
                               "Reject missing phases, concentrated stock and invalid amounts");
    const auto zero = partitionHalogen(law, 0., .5, .5);
    requireSimulationCondition(failures, zero.has_value(), "Zero F, equal solid and melt masses");
    if (!zero) {
        return;
    }
    requireSimulationCondition(failures, zero->solidKilograms == 0. && zero->meltKilograms == 0.,
                               "No transfer with zero stock");
}

} // namespace

int runHalogenTests() {
    int failures = 0;
    checkMeasurements(failures);
    checkTemperatureSensitivity(failures);
    checkTransfer(failures);
    return failures;
}

} // namespace derivean::simulation::test
