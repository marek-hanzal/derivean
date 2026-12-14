#include "SimulationTestSupport.hpp"
#include "isentropic/fn/Isentropic.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-motion/fn/RecoverMotionMaterial.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <algorithm>
#include <array>
#include <format>

namespace derivean::simulation::test {
namespace {
using namespace thermodynamics;

world::MaterialFields parcel(std::span<const world::ComponentMass> components, double volume, double energy) {
    world::MaterialFields fields{};
    fields.extents.push_back({{{{0, 0, 0}, {1, 0, 0}, {0, 6, 0}, {0, 0, volume}}}});
    fields.componentOffsets = {0, components.size()};
    fields.components.assign(components.begin(), components.end());
    fields.internalEnergyJoules = {energy};
    fields.momentumKilogramMetersPerSecond = {{5, -2, 3}};
    return fields;
}

motion::MotionMaterial equilibrate(int& failures, const world::MaterialFields& fields) {
    auto result = motion::recoverMotionMaterial(fields);
    if (!result) {
        requireSimulationCondition(failures, false, result.error().reason.c_str());
        return {};
    }
    const auto& state = result->states.front();
    requireSimulationCondition(failures,
                               state.purpose == EvaluationPurpose::occupiedVolume &&
                                   state.volumeCubicMeters ==
                                       world::materialVolumeCubicMeters(fields.extents.front()) &&
                                   state.internalEnergyJoules == fields.internalEnergyJoules.front(),
                               "Resolved state retains actual occupied volume and internal joules");
    return std::move(*result);
}

// Displace V at fixed component mass, using dU = -p dV. The centered pressure
// difference is independent of the production isentropic pressure probes.
double compressionSpeed(std::span<const world::ComponentMass> masses, std::span<const ComponentLaw> laws,
                        const ThermodynamicState& state, double strain) {
    const double change = state.volumeCubicMeters * strain;
    const auto displaced = [&](double increase) {
        return recoverFromVolumeAndEnergy(masses, laws, state.volumeCubicMeters + increase,
                                          state.internalEnergyJoules - state.pressurePascals * increase)
            .value();
    };
    const auto compressed = displaced(-change);
    const auto expanded = displaced(change);
    return std::sqrt((compressed.pressurePascals - expanded.pressurePascals) /
                     (compressed.densityKilogramsPerCubicMeter - expanded.densityKilogramsPerCubicMeter));
}

double compareCompression(int& failures, std::span<const world::ComponentMass> components,
                          std::span<const ComponentLaw> laws, const ThermodynamicState& state) {
    const auto fields = parcel(components, state.volumeCubicMeters, state.internalEnergyJoules);
    const auto result = equilibrate(failures, fields);
    if (result.states.empty()) {
        return 0;
    }
    const auto label = std::format("Compression at {} Pa, {} K and {} kg/m³", state.pressurePascals,
                                   state.temperatureKelvin, state.densityKilogramsPerCubicMeter);
    const auto& actual = result.states.front();
    requireSimulationNear(failures, label.c_str(), actual.pressurePascals, state.pressurePascals, .05, "Pa");
    requireSimulationNear(failures, label.c_str(), actual.temperatureKelvin, state.temperatureKelvin, 1.e-6, "K");
    for (std::size_t index = 0; index < state.components.size(); ++index) {
        requireSimulationNear(failures, label.c_str(), actual.components[index].liquidMassKilograms,
                              state.components[index].liquidMassKilograms, 1.e-10, "kg liquid");
    }
    const auto coarse = compressionSpeed(components, laws, state, 0x1p-19);
    const auto fine = compressionSpeed(components, laws, state, 0x1p-20);
    const auto signal = result.soundSpeedMetersPerSecond.front();
    requireSimulationNear(failures, label.c_str(), coarse, fine, .003, "m/s");
    requireSimulationNear(failures, label.c_str(), signal, fine, .05, "m/s");
    return signal;
}

void checkMeasuredLiquids(int& failures, std::span<const ComponentLaw> laws) {
    constexpr std::array metal{world::ComponentMass{ironComponent, 1.}};
    const auto liquidIron = evaluateAtPressureAndTemperature(metal, laws, 32.7e9, 2700.).value();
    requireSimulationCondition(failures, liquidIron.components.front().solidMassKilograms == 0,
                               "Kuwayama run 13 is liquid iron at nominal pressure and temperature");
    const double ironSpeed = compareCompression(failures, metal, laws, liquidIron);
    requireSimulationNear(failures, "Kuwayama run 13, 32.7 GPa and 2700 K", ironSpeed, 5400., 320., "m/s");

    constexpr std::array mineral{world::ComponentMass{forsteriteComponent, 1.}};
    const auto silicate = evaluateAtPressureAndTemperature(mineral, laws, 100000., 2273.).value();
    requireSimulationCondition(failures, silicate.components.front().solidMassKilograms == 0,
                               "Thomas and Asimow preheated liquid Mg2SiO4 at 1 bar and 2273 K");
    const double mineralSpeed = compareCompression(failures, mineral, laws, silicate);
    // Compare without widening the experimental interval to accommodate the discrepancy.
    if (currentTest.verbose) {
        std::printf("[motionMaterial] Liquid Mg2SiO4 at 1 bar and 2273 K: %.6f m/s vs shock intercept 2674 ± 188 m/s, "
                    "difference %+.6f m/s\n",
                    mineralSpeed, mineralSpeed - 2674.);
    }
}

void checkHotMixture(int& failures, std::span<const ComponentLaw> laws) {
    for (double iron : {.298, .300, .302}) {
        const std::array masses{world::ComponentMass{ironComponent, iron},
                                world::ComponentMass{forsteriteComponent, 1. - iron}};
        const auto reference =
            evaluateAtPressureAndTemperature(masses, laws, 0, 2400., {}, EvaluationPurpose::condensedReference).value();
        for (double pressure : {27.246e9, 84.013e9, 125.787e9, 148.540e9}) {
            const auto state =
                evaluateAtPressureAndEntropy(masses, laws, pressure, reference.specificEntropyJoulesPerKilogramKelvin)
                    .value();
            compareCompression(failures, masses, laws, state);
            if (pressure == 148.540e9) {
                const auto result =
                    equilibrate(failures, parcel(masses, state.volumeCubicMeters, state.internalEnergyJoules));
                if (!result.states.empty()) {
                    const auto& solved = result.states.front();
                    const auto branch =
                        laws.back().evaluate(solved.pressurePascals, solved.temperatureKelvin, solved.purpose);
                    requireSimulationCondition(
                        failures, branch && branch->upper,
                        "Published temperature must be the exact S04 solidus at the returned pressure");
                }
            }
        }
    }
}

void checkPhaseBoundary(int& failures, std::span<const ComponentLaw> laws) {
    constexpr std::array masses{world::ComponentMass{ironComponent, .3}, world::ComponentMass{forsteriteComponent, .7}};
    const auto& mineral = laws.back();
    constexpr double pressure = 24.e9;
    constexpr auto occupied = EvaluationPurpose::occupiedVolume;
    const auto limits = mineral.temperatureRange(pressure, occupied).value();
    const double liquidus = limits.transitionTemperaturesKelvin.back();
    for (double offset : {-.01, 0., .01}) {
        const auto state = evaluateAtPressureAndTemperature(masses, laws, pressure, liquidus + offset).value();
        const auto result = equilibrate(failures, parcel(masses, state.volumeCubicMeters, state.internalEnergyJoules));
        if (result.states.empty()) {
            continue;
        }
        double maximum = 0;
        for (double difference : {-2000., 2000.}) {
            const auto other = evaluateAtPressureAndEntropy(masses, laws, pressure + difference,
                                                            state.specificEntropyJoulesPerKilogramKelvin)
                                   .value();
            maximum = std::max(maximum, std::sqrt(difference / (other.densityKilogramsPerCubicMeter -
                                                                state.densityKilogramsPerCubicMeter)));
        }
        requireSimulationNear(failures, std::format("One-sided signal at 24 GPa and {} K", liquidus + offset).c_str(),
                              result.soundSpeedMetersPerSecond.front(), maximum, .05, "m/s");
    }

    // S08 eight-shell point 353 at the invariant silicate intersection, docs/initial-reference.md.
    constexpr std::array stocks{world::ComponentMass{ironComponent, 1.6527180092269252e20},
                                world::ComponentMass{forsteriteComponent, 3.8954765646839978e20}};
    const auto intersection = equilibrate(failures, parcel(stocks, 92261043008569520., 3.5326422144683074e27));
    if (!intersection.states.empty()) {
        const auto& state = intersection.states.front();
        requireSimulationCondition(failures, state.pressurePascals == mineral.solidusIntersectionPascals,
                                   "Three-state point retains its unique S04 pressure");
        const auto branch = [&](double offset) {
            return evaluateAtPressureAndEntropy(stocks, laws, state.pressurePascals + offset,
                                                state.specificEntropyJoulesPerKilogramKelvin)
                .value()
                .densityKilogramsPerCubicMeter;
        };
        const double left = std::sqrt(1.e5 / (branch(-1.e5) - branch(-2.e5)));
        const double right = std::sqrt(1.e5 / (branch(2.e5) - branch(1.e5)));
        requireSimulationNear(failures, "Faster outgoing slope at the three-state point",
                              intersection.soundSpeedMetersPerSecond.front(), std::max(left, right), .05, "m/s");
    }
}

void checkRejections(int& failures, std::span<const ComponentLaw> laws) {
    constexpr std::array masses{world::ComponentMass{ironComponent, .3}, world::ComponentMass{forsteriteComponent, .7}};
    const auto reference =
        evaluateAtPressureAndTemperature(masses, laws, 0, 2400., {}, EvaluationPurpose::condensedReference).value();
    auto fields = parcel(masses, reference.volumeCubicMeters, reference.internalEnergyJoules);
    const auto rejected = [&](const char* description, bool materialLimit) {
        const auto result = motion::recoverMotionMaterial(fields);
        requireSimulationCondition(failures,
                                   !result && result.error().point == 0 && !result.error().reason.empty() &&
                                       result.error().materialLimit == materialLimit,
                                   description);
    };
    rejected("A hot vacuum reference exceeds the occupied material domain", true);
    const auto edge =
        evaluateAtPressureAndEntropy(masses, laws, 170e9, reference.specificEntropyJoulesPerKilogramKelvin).value();
    fields = parcel(masses, edge.volumeCubicMeters, edge.internalEnergyJoules);
    const auto initial = equilibrate(failures, fields);
    fields.fieldGradientRanges = {{0, 0, 1}};
    fields.fieldGradients = {{world::MaterialFieldQuantity::momentumX, 0, {1, 2, 3}}};
    const auto repeated = equilibrate(failures, fields);
    requireSimulationCondition(
        failures, !initial.states.empty() && initial.soundSpeedMetersPerSecond == repeated.soundSpeedMetersPerSecond,
        "Momentum gradients preserve one-sided acoustic response at the 170 GPa limit");
    fields.fieldGradients.front().quantity = world::MaterialFieldQuantity::internalEnergy;
    rejected("One equilibrium cannot certify an affine energy field", false);
    fields.fieldGradientRanges.clear();
    requireSimulationCondition(failures, !motion::recoverMotionMaterial(fields),
                               "A gradient without an owner must not be discarded");
    fields.fieldGradients.clear();
    // At fixed mass a reversible strain of 2⁻³⁵ changes volume by 4096 S04 budgets.
    const double change = std::ldexp(edge.volumeCubicMeters, -35);
    const double work = edge.pressurePascals * change;
    fields = parcel(masses, edge.volumeCubicMeters + change, edge.internalEnergyJoules - work);
    const auto released = equilibrate(failures, fields);
    requireSimulationCondition(
        failures, !released.states.empty() && released.states.front().pressurePascals < edge.pressurePascals,
        "Small expansion from 170 GPa follows the supported branch");
    fields = parcel(masses, edge.volumeCubicMeters - change, edge.internalEnergyJoules + work);
    rejected("Further compression beyond 170 GPa must identify the material limit", true);
    fields.extents.front().cornersMeters.back().coordinateZ = 0.;
    rejected("Zero volume is an invalid inventory", false);
    std::stop_source cancellation;
    cancellation.request_stop();
    const auto stopped = motion::recoverMotionMaterial(fields, cancellation.get_token());
    requireSimulationCondition(failures, !stopped && !stopped.error().point,
                               "Cancellation stops before evaluating the first volume");
}
} // namespace

int runMotionMaterialTests() {
    int failures = 0;
    const std::array laws{ironLaw(), forsteriteLaw()};
    checkMeasuredLiquids(failures, laws);
    checkHotMixture(failures, laws);
    checkPhaseBoundary(failures, laws);
    checkRejections(failures, laws);
    return failures;
}
} // namespace derivean::simulation::test
