#include "SimulationTestSupport.hpp"
#include "initial-mixing-material/fn/Material.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <cmath>
#include <limits>
#include <string_view>

namespace derivean::simulation::test {
void checkMixingRejections(int& failures, const world::MaterialFields& fields,
                           const std::vector<thermodynamics::ThermodynamicState>& states) {
    const auto rejectState = [&](auto damage, const char* description) {
        auto wrong = states;
        damage(wrong.front());
        const auto result = initialMixing::inventories(fields, wrong);
        requireSimulationCondition(failures, !result && result.error().contains("Point 0"), description);
    };
    rejectState(
        [](auto& state) {
            state.purpose = thermodynamics::EvaluationPurpose::condensedReference;
        },
        "Reject a reference masquerading as occupied matter");
    rejectState(
        [](auto& state) {
            state.components.front().solidMassKilograms += 1;
        },
        "Reject an extra kilogram in the S04 phase split");
    rejectState(
        [](auto& state) {
            state.components.front().specificInternalEnergyJoulesPerKilogram = std::numeric_limits<double>::quiet_NaN();
        },
        "Reject a non-finite Fe contribution");
    rejectState(
        [](auto& state) {
            state.components.pop_back();
        },
        "Reject a missing silicate state");
    rejectState(
        [](auto& state) {
            std::swap(state.components.front(), state.components.back());
        },
        "Reject swapped Fe and silicate keys");
    rejectState(
        [](auto& state) {
            state.densityKilogramsPerCubicMeter += 1;
        },
        "Reject an S04 density differing by 1 kg/m³");

    const auto rejectFields = [&](auto damage, std::string_view diagnostic, const char* description) {
        auto wrong = fields;
        damage(wrong);
        const auto result = initialMixing::verify(fields, wrong);
        requireSimulationCondition(failures, !result && result.error().contains(diagnostic), description);
    };
    rejectFields(
        [](auto& wrong) {
            wrong.componentOffsets[1] = wrong.components.size() + 1;
        },
        "columns", "Reject malformed component spans before reading");
    rejectFields(
        [](auto& wrong) {
            wrong.components[1].component = 77;
        },
        "Point 0", "Reject unsupported chemistry");
    rejectFields(
        [](auto& wrong) {
            wrong.components[2].kilograms = -1;
        },
        "Point 1", "Reject negative Fe");
    rejectFields(
        [](auto& wrong) {
            wrong.internalEnergyJoules[1] = std::numeric_limits<double>::infinity();
        },
        "Point 1", "Reject non-finite energy");
    rejectFields(
        [](auto& wrong) {
            for (auto& corner : wrong.extents[1].cornersMeters) {
                corner.coordinateX += 1;
            }
        },
        "Point 1", "Reject translation preserving volume and density");
    rejectFields(
        [](auto& wrong) {
            wrong.extents[0].cornersMeters[1].coordinateY += 1;
        },
        "Point 0", "Reject shear preserving volume");
    rejectFields(
        [](auto& wrong) {
            wrong.momentumKilogramMetersPerSecond[0].coordinateZ = 1;
            wrong.momentumKilogramMetersPerSecond[1].coordinateZ = -1;
        },
        "Point 0", "Reject opposite impulses even when total momentum is zero");
    rejectFields(
        [](auto& wrong) {
            wrong.components[0].kilograms -= 0.125;
            wrong.components[2].kilograms += 0.125;
        },
        "kg/m³", "Reject missing counterflow even when global Fe and silicate close");
    rejectFields(
        [](auto& wrong) {
            wrong.components[3].kilograms = std::nextafter(20., 21.) - 6;
        },
        "Point 1", "Reject a changed S01 point mass within global rounding allowance");
    rejectFields(
        [](auto& wrong) {
            wrong.components[0].kilograms -= 0.125;
            wrong.components[1].kilograms += 0.125;
        },
        "Total Fe", "Reject Fe silently converted into silicate at fixed point mass");
    auto pure = fields;
    for (auto& component : pure.components) {
        if (component.component == thermodynamics::forsteriteComponent) {
            component.kilograms = 0;
        }
    }
    auto trace = pure;
    trace.components[1].kilograms = std::numeric_limits<double>::epsilon() / 4;
    const auto leaked = initialMixing::verify(pure, trace);
    requireSimulationCondition(failures, !leaked && leaked.error().contains("Total Mg2SiO4"),
                               "Detect added trace silicate even when Fe and rounded point masses are unchanged");
    rejectFields(
        [](auto& wrong) {
            wrong.internalEnergyJoules[1] += 1;
        },
        "Total internal energy", "Reject a single extra joule independently of both conserved masses");
}
} // namespace derivean::simulation::test
