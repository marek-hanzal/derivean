#include "mixture/Checks.hpp"
#include <limits>

namespace derivean::simulation::test::mixture {
namespace {
// Two specified jumps at 100 MPa. One enters a partial melt, the other stays solid.
constexpr ComponentLaw partial{
    11,
    1e8,
    1e8,
    0,
    [](double, EvaluationPurpose purpose) -> std::expected<TemperatureRange, ThermodynamicError> {
        if (purpose == EvaluationPurpose::condensedReference) {
            return TemperatureRange{2400, 2400};
        }
        return TemperatureRange{2000, 2200, {2000, 2200}};
    },
    [](double, double temperature,
       EvaluationPurpose purpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
        if (purpose == EvaluationPurpose::condensedReference) {
            return ComponentEquilibrium{{1, 0, 350e-6, 600000, 300}};
        }
        const double fraction = 0.8 + (temperature - 2000) / 1000;
        const PhaseProperties upper{fraction, (1 - fraction) * 250e-6, fraction * 350e-6,
                                    200000 + (temperature - 2000) * 1000, 101.5 + 1000 * std::log(temperature / 2000)};
        if (temperature == 2000) {
            return ComponentEquilibrium{{0, 300e-6, 0, 0, 0}, upper};
        }
        return ComponentEquilibrium{upper};
    }};
constexpr ComponentLaw solid{
    22,
    1e8,
    1e8,
    0,
    [](double, EvaluationPurpose) -> std::expected<TemperatureRange, ThermodynamicError> {
        return TemperatureRange{2000, 2000, {2000}};
    },
    [](double, double, EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
        return ComponentEquilibrium{{0, 100e-6, 0, 0, 0}, PhaseProperties{0, 90e-6, 0, 100000, 49.5}};
    }};
constexpr ComponentLaw laws[]{partial, solid};
constexpr world::ComponentMass point[]{{11, 1}};
constexpr world::ComponentMass pair[]{{11, 1}, {22, 1}};
constexpr LiquidMassFraction split[]{{11, 0.2}};

template <int changeCubicCentimeters> constexpr ComponentLaw solidJump(std::uint32_t key) {
    ComponentLaw jump = solid;
    jump.component = key;
    jump.evaluate = [](double, double, EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
        // At 100 MPa each extra cm³ costs 100 J of the same 100 kJ latent enthalpy.
        return ComponentEquilibrium{
            {0, 100e-6, 0, 0, 0},
            PhaseProperties{0, (100 + changeCubicCentimeters) * 1e-6, 0, 100000.0 - 100 * changeCubicCentimeters, 50}};
    };
    return jump;
}

void checkThreeTransitions(int& failures) {
    constexpr ComponentLaw jumps[]{solidJump<10>(33), solidJump<20>(11), solidJump<30>(22)};
    constexpr world::ComponentMass sample[]{{22, 1}, {33, 1}, {11, 1}};
    // Both (1/2, 1/2, 1/2) and (1/4, 1, 1/4) add 30 cm³ and 150 kJ of enthalpy.
    const auto result = recoverFromVolumeAndEnergy(sample, jumps, 330e-6, 147000);
    rejected(failures, result, ThermodynamicFailure::ambiguousState, "Three transitions at 330 cm³ and 147 kJ");
    requireSimulationCondition(failures, !result && result.error().components == std::vector<std::uint32_t>{11, 22, 33},
                               "Identify all three unresolved components in key order");
    rejected(failures, recoverFromVolumeAndEnergy(sample, jumps, 350e-6, 145000),
             ThermodynamicFailure::unsupportedState, "350 cm³ exceeds 340 cm³ at the same enthalpy");
}

void checkSimultaneous(int& failures) {
    // ΔV = 30 x − 10 y cm³ and ΔU = 200 x + 100 y kJ. Solve for x=1/4 and y=1/2.
    const auto result = recoverFromVolumeAndEnergy(pair, laws, 402.5e-6, 100000);
    if (accepted(failures, result, "Two independent transitions at 402.5 cm³ and 100 kJ")) {
        const auto& first = result->components.at(0);
        const auto& second = result->components.at(1);
        requireSimulationNear(failures, "Partial upper limit", first.liquidMassKilograms, 0.2, 1e-13, "kg");
        requireSimulationNear(failures, "Residual solid at upper limit", first.solidVolumeCubicMeters, 237.5e-6, 1e-18,
                              "m³");
        requireSimulationNear(failures, "Liquid at upper limit", first.liquidVolumeCubicMeters, 70e-6, 1e-18, "m³");
        requireSimulationNear(failures, "Solid transition", second.solidVolumeCubicMeters, 95e-6, 1e-18, "m³");
        requireSimulationCondition(failures, second.liquidMassKilograms == 0 && second.solidMassKilograms == 1,
                                   "Solid transition adds no melt");
    }
    const auto known = evaluateAtPressureAndTemperature(pair, laws, 1e8, 2000, {split, 100000});
    if (accepted(failures, known, "Split first component, solve second from net energy")) {
        requireSimulationNear(failures, "Net volume", known->volumeCubicMeters, 402.5e-6, 1e-18, "m³");
    }
    const LiquidMassFraction unchanged[]{{22, 0}};
    rejected(failures, evaluateAtPressureAndTemperature(pair, laws, 1e8, 2000, {unchanged, 100000}),
             ThermodynamicFailure::ambiguousState, "Zero liquid in second solid leaves both endpoint shares free");
    ComponentLaw duplicate[]{solid, solid};
    duplicate[0].component = 11;
    const auto ambiguous = recoverFromVolumeAndEnergy(pair, duplicate, 190e-6, 100000);
    rejected(failures, ambiguous, ThermodynamicFailure::ambiguousState, "Identical transitions only determine the sum");
    requireSimulationCondition(failures,
                               !ambiguous && ambiguous.error().components == std::vector<std::uint32_t>{11, 22},
                               "Identify both unresolved components");
}
} // namespace

void checkDiscontinuities(int& failures) {
    checkSimultaneous(failures);
    checkThreeTransitions(failures);
    const auto first = evaluateAtPressureAndTemperature(point, laws, 1e8, 2000, {split});
    if (accepted(failures, first, "Liquid fraction 0.2 requires upper endpoint share 0.25")) {
        requireSimulationNear(failures, "Partial upper limit", first->internalEnergyJoules, 50000, 1e-9, "J");
    }
    const auto unique = recoverFromVolumeAndEnergy(point, laws, 340e-6, 300000);
    if (accepted(failures, unique, "Unique partial melt at 340 cm³ and 300 kJ")) {
        requireSimulationNear(failures, "Above jump", unique->temperatureKelvin, 2100, 1e-10, "K");
        requireSimulationNear(failures, "Continuous partial melt", unique->components.front().liquidMassKilograms, 0.9,
                              1e-13, "kg");
    }
    const auto reference =
        evaluateAtPressureAndTemperature(point, laws, 0, 2400, {}, EvaluationPurpose::condensedReference);
    requireSimulationCondition(failures, reference && reference->purpose == EvaluationPurpose::condensedReference,
                               "Explicit 0 Pa reference uses the reference domain");
}

void checkRejections(int& failures) {
    using enum ThermodynamicFailure;
    constexpr double missing = std::numeric_limits<double>::quiet_NaN();
    constexpr world::ComponentMass repeated[]{{11, 1}, {11, 0}};
    constexpr world::ComponentMass empty[]{{11, 0}};
    constexpr world::ComponentMass negative[]{{11, -1}};
    constexpr ComponentLaw duplicates[]{partial, partial};
    ComponentLaw flat[]{solid};
    flat[0].component = 11;
    flat[0].maximumPressurePascals = 2e8;
    rejected(failures, recoverFromVolumeAndEnergy(point, flat, 100e-6, 0), ambiguousState,
             "Pressure-independent solid endpoint leaves pressure unresolved");
    rejected(failures, evaluateAtPressureAndTemperature(repeated, laws, 1e8, 2100), invalidInput, "Duplicate key");
    rejected(failures, evaluateAtPressureAndTemperature(point, duplicates, 1e8, 2100), invalidInput, "Duplicate law");
    rejected(failures, evaluateAtPressureAndTemperature(point, {}, 1e8, 2100), unknownComponent,
             "Missing component law");
    rejected(failures, evaluateAtPressureAndTemperature(empty, laws, 1e8, 2100), invalidInput, "No material");
    rejected(failures, evaluateAtPressureAndTemperature(negative, laws, 1e8, 2100), invalidInput,
             "Negative component mass");
    rejected(failures, evaluateAtPressureAndTemperature(point, laws, missing, 2100), invalidInput,
             "Nonfinite pressure");
    rejected(failures, evaluateAtPressureAndTemperature(point, laws, 1e8, 0), invalidInput,
             "Zero absolute temperature");
    rejected(failures, evaluateAtPressureAndTemperature(point, laws, 1e8, 2100, {.internalEnergyJoules = missing}),
             invalidInput, "Nonfinite energy constraint");
    rejected(failures, evaluateAtPressureAndTemperature(point, laws, 1e8, std::nextafter(2200.0, 2300.0)),
             unsupportedState, "One unit in the last place above temperature range");
    rejected(failures, evaluateAtPressureAndTemperature(point, laws, 0, 2400), unsupportedState,
             "Reference is not an occupied volume");
    rejected(failures,
             evaluateAtPressureAndTemperature(point, laws, 1e8, 2400, {}, EvaluationPurpose::condensedReference),
             invalidInput, "Nonzero reference pressure");
    rejected(failures, recoverFromVolumeAndEnergy(point, laws, 0, 200000), invalidInput, "Zero occupied volume");
    rejected(failures, recoverFromVolumeAndEnergy(point, laws, 300e-6, missing), invalidInput, "Nonfinite energy");
    rejected(failures, recoverFromVolumeAndEnergy(point, laws, 350e-6, 600000), unsupportedState,
             "Reference inventory outside occupied range");
    rejected(failures, recoverFromVolumeAndEnergy(point, laws, 1e-6, 300000), unsupportedState,
             "No joint pressure and temperature");
    for (double fraction : {missing, -0.01, 0.81, 1.01}) {
        const LiquidMassFraction forbidden[]{{11, fraction}};
        rejected(failures, evaluateAtPressureAndTemperature(point, laws, 1e8, 2000, {forbidden}), invalidInput,
                 "Liquid share outside allowed jump");
    }
    const LiquidMassFraction repeatedSplit[]{{11, 0.2}, {11, 0.2}};
    const LiquidMassFraction absent[]{{22, 0}};
    rejected(failures, evaluateAtPressureAndTemperature(point, laws, 1e8, 2000, {repeatedSplit}), invalidInput,
             "Duplicate fraction key");
    rejected(failures, evaluateAtPressureAndTemperature(point, laws, 1e8, 2000, {absent}), invalidInput,
             "Absent component in constraint");
    rejected(failures, evaluateAtPressureAndTemperature(point, laws, 1e8, 2100, {split}), invalidInput,
             "Contradicts unique melt fraction");
}
} // namespace derivean::simulation::test::mixture
