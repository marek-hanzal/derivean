#include "CheckDiagnosticInventory.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"
#include <bit>
#include <boost/multiprecision/cpp_int.hpp>
#include <cstdio>
#include <limits>
#include <map>

namespace derivean::engine::test::planetDiagnosticsReplay {
namespace {
using ExactNumber = boost::multiprecision::cpp_rational;

struct WeightedRange {
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    ExactNumber total = 0;

    void add(double value, const ExactNumber& mass) {
        minimum = std::min(minimum, value);
        maximum = std::max(maximum, value);
        total += world::rationalCoordinate(value) * mass;
    }
};

void expectStock(double actual, const ExactNumber& exact, std::string_view quantity) {
    const auto nearest = world::roundRationalToBinary64(exact);
    // Allow four binary64 roundings in the reported weighted values. The reference sums the
    // exact representations of the source values before its single conversion to binary64.
    compare(actual, nearest, quantity, 4 * std::numeric_limits<double>::epsilon() * std::abs(nearest));
}

void checkRange(const planetDiagnostics::MassWeightedRange& actual, const WeightedRange& expected,
                const ExactNumber& mass, std::string_view quantity) {
    compare(actual.minimum, expected.minimum, std::format("{} minimum", quantity));
    compare(actual.maximum, expected.maximum, std::format("{} maximum", quantity));
    expectStock(actual.massWeightedMean, expected.total / mass, std::format("{} mass-weighted mean", quantity));
}
} // namespace

void checkInventory(const planetRun::Snapshot& snapshot) {
    const auto& fields = *snapshot.sample->matter->fields;
    const auto inventory = planetDiagnostics::readPlanetInventory(snapshot);
    const auto prefix = std::format("revision {}", fields.revision);
    const auto requireReading = [&](const auto& value, std::string_view quantity) {
        if (!value) {
            throw std::runtime_error(std::format("{} | missing {} | {}", prefix, quantity, value.error()));
        }
    };
    requireReading(inventory.material, "S01 inventory");
    requireReading(inventory.homogeneousMotion, "S01 motion");
    requireReading(inventory.thermodynamics, "S04 stock");
    requireReading(inventory.gravitationalPotentialEnergyJoules, "S05 energy");

    ExactNumber totalMass = 0;
    ExactNumber internalEnergy = 0;
    ExactNumber liquidMass = 0;
    std::map<std::uint32_t, ExactNumber> componentMasses;
    WeightedRange temperature;
    WeightedRange pressure;
    for (std::size_t owner = 0; owner < fields.extents.size(); ++owner) {
        ExactNumber ownerMass = 0;
        for (auto component = fields.componentOffsets[owner]; component < fields.componentOffsets[owner + 1];
             ++component) {
            const auto& [key, kilograms] = fields.components[component];
            ownerMass += world::rationalCoordinate(kilograms);
            componentMasses[key] += world::rationalCoordinate(kilograms);
        }
        totalMass += ownerMass;
        internalEnergy += world::rationalCoordinate(fields.internalEnergyJoules[owner]);
        require(fields.momentumKilogramMetersPerSecond[owner] == world::Vector3Double{},
                std::format("{} | owner {} has nonzero momentum in kg m/s", prefix, owner));
        const auto& thermodynamics = snapshot.material.at(owner);
        temperature.add(thermodynamics.temperatureKelvin, ownerMass);
        pressure.add(thermodynamics.pressurePascals, ownerMass);
        for (const auto& component : thermodynamics.components) {
            liquidMass += world::rationalCoordinate(component.liquidMassKilograms);
        }
    }

    const auto& material = *inventory.material;
    require(material.materialOwnerCount == fields.extents.size() &&
                material.componentMasses.size() == componentMasses.size(),
            prefix + " | material owner or component count differs from the exact source");
    auto expectedComponent = componentMasses.begin();
    for (const auto& component : material.componentMasses) {
        require(component.component == expectedComponent->first, prefix + " | unexpected or unordered component key");
        expectStock(component.kilograms, expectedComponent->second,
                    std::format("{} | component {} kg", prefix, component.component));
        ++expectedComponent;
    }
    expectStock(material.massKilograms, totalMass, prefix + " | mass kg");
    expectStock(material.internalEnergyJoules, internalEnergy, prefix + " | internal energy J");
    require(material.momentumKilogramMetersPerSecond == world::Vector3Double{} &&
                inventory.homogeneousMotion->kineticEnergyJoules == 0 &&
                inventory.homogeneousMotion->angularMomentumKilogramMetersSquaredPerSecond == world::Vector3Double{},
            prefix + " | zero momentum in every source volume must give zero linear momentum, kinetic energy and "
                     "angular momentum");
    const auto& thermo = *inventory.thermodynamics;
    checkRange(thermo.temperatureKelvin, temperature, totalMass, prefix + " | temperature K");
    checkRange(thermo.pressurePascals, pressure, totalMass, prefix + " | pressure Pa");
    expectStock(thermo.coveredMassKilograms, totalMass, prefix + " | S04 covered kg");
    expectStock(thermo.liquidMassKilograms, liquidMass, prefix + " | liquid kg");
    expectStock(thermo.liquidMassFraction, liquidMass / totalMass, prefix + " | liquid mass fraction");
    require(std::bit_cast<std::uint64_t>(*inventory.gravitationalPotentialEnergyJoules) ==
                std::bit_cast<std::uint64_t>(snapshot.mechanics.potentialEnergyJoules),
            prefix + " | reported gravity energy J differs from the committed S05 source");
    std::printf("S09j inventory | revision=%llu owners=%zu mass=%.17g kg internal=%.17g J gravity=%.17g J "
                "temperature=%.17g K pressure=%.17g Pa liquid=%.17g kg motion=0 J\n",
                static_cast<unsigned long long>(fields.revision), material.materialOwnerCount, material.massKilograms,
                material.internalEnergyJoules, *inventory.gravitationalPotentialEnergyJoules,
                thermo.temperatureKelvin.massWeightedMean, thermo.pressurePascals.massWeightedMean,
                thermo.liquidMassKilograms);
}

void checkRemapBalance(const planetRun::Snapshot& before, const planetRun::Snapshot& after) {
    require(after.lastInterval && after.lastInterval->endpointBalance, "missing the first remap endpoint balance");
    const auto& balance = *after.lastInterval->endpointBalance;
    const auto& openingFields = *before.sample->matter->fields;
    const auto& closingFields = *after.sample->matter->fields;
    const auto energy = [](const world::MaterialFields& fields) {
        ExactNumber total = 0;
        for (const double joules : fields.internalEnergyJoules) {
            total += world::rationalCoordinate(joules);
        }
        return total;
    };
    const ExactNumber energyChange = energy(closingFields) - energy(openingFields);
    const auto components = [](const world::MaterialFields& fields) {
        std::map<std::uint32_t, ExactNumber> amounts;
        for (const auto& [key, kilograms] : fields.components) {
            amounts[key] += world::rationalCoordinate(kilograms);
        }
        return amounts;
    };
    const auto openingMasses = components(openingFields);
    const auto closingMasses = components(closingFields);
    require(balance.components.size() == openingMasses.size() && openingMasses.size() == closingMasses.size(),
            "revision 2 remap endpoint must retain each independently summed component");
    compare(balance.internalEnergyJoules, world::roundRationalToBinary64(energyChange),
            "revision 2 remap endpoint energy in J");
    for (const auto& component : balance.components) {
        const ExactNumber difference = closingMasses.at(component.component) - openingMasses.at(component.component);
        compare(component.kilograms, world::roundRationalToBinary64(difference),
                std::format("revision 2 remap endpoint component {} in kg", component.component));
    }
    const auto& receipt = *after.lastInterval;
    const auto openingPotential = before.mechanics.potentialEnergyJoules;
    const auto closingPotential = after.mechanics.potentialEnergyJoules;
    require(openingPotential != closingPotential && receipt.gravitationalRemapAllowanceJoules,
            "revision 2 remap must expose the nonidentical S05 estimates and their remap allowance");
    compare(receipt.gravitationalPotentialEnergyChangeJoules, closingPotential - openingPotential,
            "revision 2 difference of stored S05 estimates in J");
    // Numerical relative allowance from docs/planet-adaptation.md, Derived values and physical limits.
    constexpr double relativeAllowance = 2e-4 + 1e-10 + 1024 * std::numeric_limits<double>::epsilon();
    const auto allowanceJoules = relativeAllowance * std::abs(openingPotential);
    compare(*receipt.gravitationalRemapAllowanceJoules, allowanceJoules, "revision 2 S05 remap allowance in J");
    require(std::abs(receipt.gravitationalPotentialEnergyChangeJoules) <= allowanceJoules,
            "revision 2 S05 estimate difference exceeded the published remap allowance");
    std::printf("S09j remap | revision 1 -> 2, repairs=%llu parents=%llu unresolved=%llu internal change=%.17g J, "
                "S05 estimate change=%.17g J, S05 remap allowance=%.17g J\n",
                static_cast<unsigned long long>(receipt.counts.spatialRepairs),
                static_cast<unsigned long long>(receipt.counts.refinedParents),
                static_cast<unsigned long long>(receipt.counts.deferredRefinements), balance.internalEnergyJoules,
                receipt.gravitationalPotentialEnergyChangeJoules, allowanceJoules);
}

void checkUnrelatedColumns(const planetRun::Snapshot& snapshot, const planetRun::Snapshot& earlier) {
    auto mixed = snapshot;
    mixed.material = earlier.material;
    mixed.mechanics = earlier.mechanics;
    const auto result = planetDiagnostics::readPlanetInventory(mixed);
    require(!result.thermodynamics && !result.thermodynamics.error().empty() &&
                !result.gravitationalPotentialEnergyJoules &&
                !result.gravitationalPotentialEnergyJoules.error().empty(),
            "S04 and S05 columns from an earlier revision must have explicit unavailability");
    require(result.material && result.homogeneousMotion && result.homogeneousMotion->kineticEnergyJoules == 0,
            "unrelated S04 and S05 columns hid S01 and its measured zero motion");
}

void readRepeatedly(const planetRun::Snapshot& snapshot) {
    for (unsigned read = 0; read < 32; ++read) {
        const auto inventory = planetDiagnostics::readPlanetInventory(snapshot);
        require(inventory.material && inventory.material->materialOwnerCount == snapshot.material.size() &&
                    inventory.homogeneousMotion && inventory.thermodynamics &&
                    inventory.gravitationalPotentialEnergyJoules,
                std::format("passive read {} lost its committed inventory at revision {}", read,
                            snapshot.sample->matter->fields->revision));
    }
}
} // namespace derivean::engine::test::planetDiagnosticsReplay
