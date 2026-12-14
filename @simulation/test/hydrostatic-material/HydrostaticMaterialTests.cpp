#include "SimulationTestSupport.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <format>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
void checkHydrostaticTransitions(int& failures);
void checkHydrostaticCoexistence(int& failures, double pressurePascals, double temperatureKelvin);

namespace {
using hydrostatic::evaluateMaterial;
using hydrostatic::evaluateMaterialState;
using hydrostatic::recoverMaterialStates;
using thermodynamics::forsteriteComponent;
using thermodynamics::ironComponent;
using enum thermodynamics::ThermodynamicFailure;

constexpr double pressurePascals = 1.e10;
constexpr double kilograms = 2.5;
constexpr std::array iron{world::ComponentMass{ironComponent, kilograms}};
constexpr std::array halfLiquid{thermodynamics::LiquidMassFraction{ironComponent, 0.5}};

void checkBranchProbe(int& failures, double pressure, double otherPressure, double temperature) {
    const hydrostatic::MaterialRequest request{iron, 0.5, pressure, temperature, {}};
    const auto response = evaluateMaterial(request);
    if (!response || !response->differentPhase) {
        throw std::runtime_error(std::format("Missing branch probe for Fe at {} Pa and {} K", pressure, temperature));
    }
    const auto description = std::format("Fe at {} K from {} Pa", temperature, pressure);
    const auto probe = response->differentPhase;
    using enum hydrostatic::PhaseProbe;
    requireSimulationCondition(failures, probe(request, otherPressure) == alternative,
                               std::format("{} must probe the branch at {} Pa", description, otherPressure).c_str());
    requireSimulationCondition(failures, probe(request, pressure) == unchanged,
                               (description + " must recognize the same pressure").c_str());
    requireSimulationCondition(failures, probe(request, 0.) == unavailable,
                               (description + " must reject an occupied probe at 0 Pa").c_str());
}

void checkShellConstraints(int& failures, double temperatureKelvin) {
    const auto unresolved = evaluateMaterial({iron, 0.5, pressurePascals, temperatureKelvin, {}});
    requireSimulationCondition(failures,
                               !unresolved && unresolved.error().failure == ambiguousState &&
                                   unresolved.error().components == std::vector<std::uint32_t>{ironComponent},
                               "Fe at 10 GPa on melting boundary requires an additional constraint");

    const auto limits = thermodynamics::ironLaw().evaluate(pressurePascals, temperatureKelvin,
                                                           thermodynamics::EvaluationPurpose::occupiedVolume);
    if (!limits || !limits->upper) {
        throw std::runtime_error("Expected two Fe endpoints at 10 GPa on the S04 melting boundary");
    }
    const double volume =
        (limits->lower.solidVolumeCubicMetersPerKilogram + limits->upper->liquidVolumeCubicMetersPerKilogram) / 2;
    const double energy = (limits->lower.specificInternalEnergyJoulesPerKilogram +
                           limits->upper->specificInternalEnergyJoulesPerKilogram) /
                          2;
    const auto checkSplit = [&](thermodynamics::PhaseConstraints constraints, const char* inputs) {
        const auto result = evaluateMaterial({iron, 0.5, pressurePascals, temperatureKelvin, constraints});
        if (!result) {
            throw std::runtime_error(std::format("{} failed with {}", inputs, result.error().reason));
        }
        constexpr double roundoff = 16 * std::numeric_limits<double>::epsilon();
        requireSimulationNear(failures, inputs, result->specificVolumeCubicMetersPerKilogram, volume, roundoff * volume,
                              "m³/kg");
        requireSimulationNear(failures, inputs, result->specificInternalEnergyJoulesPerKilogram, energy,
                              roundoff * energy, "J/kg");
    };
    checkSplit({halfLiquid}, "2.5 kg Fe at 10 GPa with 50% liquid specified");
    checkSplit({{}, kilograms * energy}, "2.5 kg Fe at 10 GPa with total energy of a 50% split");
    const auto wrongUnits = evaluateMaterial({iron, 0.5, pressurePascals, temperatureKelvin, {halfLiquid, energy}});
    requireSimulationCondition(failures, !wrongUnits && wrongUnits.error().failure == invalidInput,
                               "2.5 kg Fe at 10 GPa rejects specific energy supplied as total joules");
}

world::MaterialPointInput point(double offsetMeters, std::span<const world::ComponentMass> components,
                                const thermodynamics::ThermodynamicState& state) {
    const double heightMeters = 6 * state.volumeCubicMeters;
    return {{{world::Vector3Double{offsetMeters, 0, 0},
              {offsetMeters + 1, 0, 0},
              {offsetMeters, 1, 0},
              {offsetMeters, 0, heightMeters}}},
            {components.begin(), components.end()},
            state.internalEnergyJoules,
            {}};
}

void checkStoredStates(int& failures, double temperatureKelvin) {
    constexpr std::array mixture{world::ComponentMass{forsteriteComponent, 7}, world::ComponentMass{ironComponent, 3}};
    const auto mixed = evaluateMaterialState({mixture, 0.25, 1.e9, 2000, {}});
    const auto melting = evaluateMaterialState({iron, 0.75, pressurePascals, temperatureKelvin, {halfLiquid}});
    if (!mixed || !melting) {
        throw std::runtime_error(!mixed ? mixed.error().reason : melting.error().reason);
    }
    const std::array points{point(0, mixture, *mixed), point(2, iron, *melting)};
    const auto fields = world::assembleMaterialFields(points, 1);
    if (!fields) {
        throw std::runtime_error(fields.error());
    }
    const auto recovered = recoverMaterialStates(**fields);
    if (!recovered) {
        throw std::runtime_error(recovered.error().materialError.reason);
    }
    const auto& blend = recovered->at(0).components;
    requireSimulationCondition(failures,
                               recovered->size() == 2 && blend.size() == 2 && blend[0].component == ironComponent &&
                                   blend[0].liquidMassKilograms == 3 && blend[1].component == forsteriteComponent &&
                                   blend[1].solidMassKilograms == 7,
                               "10 kg at 1 GPa and 2000 K retains liquid Fe and solid Mg2SiO4 by key");
    const auto& state = recovered->at(1);
    constexpr auto inputs = "2.5 kg Fe at 10 GPa and 50% liquid recovered from one tetrahedron";
    requireSimulationCondition(failures,
                               state.purpose == thermodynamics::EvaluationPurpose::occupiedVolume &&
                                   state.volumeCubicMeters == world::materialVolumeCubicMeters(points[1].extent) &&
                                   state.internalEnergyJoules == points[1].internalEnergyJoules,
                               inputs);
    requireSimulationNear(failures, inputs, state.pressurePascals, pressurePascals, 0.05, "Pa");
    requireSimulationNear(failures, inputs, state.temperatureKelvin, temperatureKelvin, 1.e-6, "K");
    requireSimulationNear(failures, inputs, state.components.at(0).liquidMassKilograms / kilograms, 0.5, 1.e-10,
                          "liquid mass fraction");

    auto changed = **fields;
    changed.internalEnergyJoules[1] += 2500;
    const auto heated = recoverMaterialStates(changed);
    requireSimulationCondition(failures,
                               heated && heated->at(0).pressurePascals == recovered->at(0).pressurePascals &&
                                   heated->at(1).components.at(0).liquidMassKilograms > kilograms / 2,
                               "Adding 2500 J at fixed volume changes the Fe split only in the heated point");
    changed = **fields;
    changed.extents[1].cornersMeters[3].coordinateZ *= 1.00001;
    const auto expanded = recoverMaterialStates(changed);
    requireSimulationCondition(failures, expanded && expanded->at(1).pressurePascals < state.pressurePascals,
                               "Expanding the Fe volume by 10 parts per million at fixed energy lowers its pressure");
    changed = **fields;
    changed.components.back().component = 77;
    const auto invalid = recoverMaterialStates(changed);
    requireSimulationCondition(failures,
                               !invalid && invalid.error().point == 1 &&
                                   invalid.error().materialError.failure == unknownComponent &&
                                   invalid.error().materialError.components == std::vector<std::uint32_t>{77},
                               "Unknown key 77 in point 1 rejects the batch and identifies the failing inventory");
    changed = **fields;
    changed.componentOffsets[1] = changed.components.size() + 1;
    const auto malformed = recoverMaterialStates(changed);
    requireSimulationCondition(
        failures, !malformed && !malformed.error().point && malformed.error().materialError.failure == invalidInput,
        "An out-of-range component offset rejects the fields before reading a point");
}
} // namespace

int runHydrostaticMaterialTests() {
    int failures = 0;
    for (double pressure : {0., 1000., 2000.}) {
        const auto result = evaluateMaterial({iron, 0.99, pressure, 2400, {}});
        const bool accepted = pressure == 2000;
        requireSimulationCondition(
            failures, accepted ? result.has_value() : (!result && result.error().failure == unsupportedState),
            std::format("Fe at 2400 K and {} Pa expects {}", pressure,
                        accepted ? "occupied matter" : "unsupported state")
                .c_str());
    }
    const auto range =
        thermodynamics::ironLaw().temperatureRange(pressurePascals, thermodynamics::EvaluationPurpose::occupiedVolume);
    if (!range || range->transitionTemperaturesKelvin.empty()) {
        throw std::runtime_error("Expected a melting boundary for Fe at 10 GPa");
    }
    const double temperatureKelvin = range->transitionTemperaturesKelvin.back();
    // Cross both solid transitions and melting at 10 GPa without probing exact coexistence.
    for (double transition : range->transitionTemperaturesKelvin) {
        checkBranchProbe(failures, pressurePascals * 0.99, pressurePascals * 1.01, transition);
    }
    checkShellConstraints(failures, temperatureKelvin);
    checkStoredStates(failures, temperatureKelvin);
    checkHydrostaticCoexistence(failures, pressurePascals, temperatureKelvin);
    checkHydrostaticTransitions(failures);
    return failures;
}
} // namespace derivean::simulation::test
