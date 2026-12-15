#include "PlanetInventory.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <array>
#include <limits>
#include <span>

namespace derivean::engine::test::planetChecks {
namespace {
namespace thermal = simulation::thermodynamics;
using Stocks = std::span<const world::ComponentMass>;

auto forward(Stocks stocks, const thermal::ThermodynamicState& state) {
    static const std::array laws{thermal::ironLaw(), thermal::forsteriteLaw()};
    const auto evaluate = [&](thermal::PhaseConstraints constraints) {
        return thermal::evaluateAtPressureAndTemperature(stocks, laws, state.pressurePascals, state.temperatureKelvin,
                                                         constraints);
    };
    auto result = evaluate({});
    if (result || result.error().failure != thermal::ThermodynamicFailure::ambiguousState) {
        return result;
    }
    // A coexistence temperature does not select a phase fraction. Supply only the unresolved fractions.
    std::vector<thermal::LiquidMassFraction> fractions;
    for (std::size_t index = 0; index < stocks.size(); ++index) {
        const auto& stock = stocks[index];
        if (std::ranges::contains(result.error().components, stock.component)) {
            fractions.push_back({stock.component, state.components.at(index).liquidMassKilograms / stock.kilograms});
        }
    }
    return evaluate({fractions});
}

void verify(Stocks stocks, const thermal::ThermodynamicState& state, const std::string& location) {
    require(state.purpose == thermal::EvaluationPurpose::occupiedVolume && state.components.size() == stocks.size(),
            location + " incomplete S04 column");
    const auto recovered = forward(stocks, state);
    require(recovered.has_value(), recovered ? "" : location + " " + recovered.error().reason);
    // Re-evaluate the reported pressure and temperature on the same S04 branch. Recovering a liquid
    // fraction from rounded kilograms and publishing it again costs a few additional roundings.
    constexpr double epsilon = std::numeric_limits<double>::epsilon();
    double magnitude = 0;
    double occupied = 0;
    double energy = 0;
    for (std::size_t index = 0; index < stocks.size(); ++index) {
        const auto& actual = state.components.at(index);
        const auto& expected = recovered->components.at(index);
        const auto& stock = stocks[index];
        require(actual.component == stock.component && expected.component == stock.component,
                location + " S04 changed the component order");
        const auto label = std::format("{} component {}", location, stock.component);
        compare(actual.solidMassKilograms, expected.solidMassKilograms, label + " solid kg",
                4 * epsilon * stock.kilograms);
        compare(actual.liquidMassKilograms, expected.liquidMassKilograms, label + " liquid kg",
                4 * epsilon * stock.kilograms);
        compare(actual.solidVolumeCubicMeters, expected.solidVolumeCubicMeters, label + " solid m^3",
                4 * epsilon * state.volumeCubicMeters);
        compare(actual.liquidVolumeCubicMeters, expected.liquidVolumeCubicMeters, label + " liquid m^3",
                4 * epsilon * state.volumeCubicMeters);
        const double specificEnergy = expected.specificInternalEnergyJoulesPerKilogram;
        const double contribution = stock.kilograms * actual.specificInternalEnergyJoulesPerKilogram;
        magnitude += std::abs(contribution);
        energy += contribution;
        occupied += actual.solidVolumeCubicMeters + actual.liquidVolumeCubicMeters;
        compare(actual.specificInternalEnergyJoulesPerKilogram, specificEnergy, label + " J/kg",
                4 * epsilon * std::abs(specificEnergy));
    }
    compare(state.specificEntropyJoulesPerKilogramKelvin, recovered->specificEntropyJoulesPerKilogramKelvin,
            location + " J/(kg K)", 4 * epsilon * std::abs(recovered->specificEntropyJoulesPerKilogramKelvin));
    // Test the published phases against the same constraints as the S08 inventory. Re-adding two
    // rounded constituents costs two epsilons beyond the S04 inverse budgets (docs/seeded-checks.md).
    const double scale =
        std::max({std::abs(state.internalEnergyJoules), magnitude, state.pressurePascals * state.volumeCubicMeters});
    compare(occupied, state.volumeCubicMeters, location + " phase m^3", 34 * epsilon * state.volumeCubicMeters);
    compare(energy, state.internalEnergyJoules, location + " phase J", 258 * epsilon * scale);
}
} // namespace

void checkInitialMaterial(const world::MaterialFields& fields, const planetRun::MaterialColumn::States& initial,
                          const planetRun::MaterialColumn::States& instant) {
    require(initial.size() == fields.extents.size() && instant.size() == initial.size(),
            "S08 and S10 must cover the same inventory");
    for (std::uint32_t point = 0; point < initial.size(); ++point) {
        const auto stocks = world::pointComponents(fields, point);
        const auto volume = world::materialVolumeCubicMeters(fields.extents.at(point));
        const auto density = world::componentMassKilograms(stocks) / volume;
        for (const auto* states : {&initial, &instant}) {
            const auto& state = states->at(point);
            const auto location =
                std::format("{} point {} at {:.17g} Pa and {:.17g} K", states == &initial ? "S08" : "S10", point,
                            state.pressurePascals, state.temperatureKelvin);
            compare(state.volumeCubicMeters, volume, location + " m^3");
            compare(state.internalEnergyJoules, fields.internalEnergyJoules.at(point), location + " J");
            compare(state.densityKilogramsPerCubicMeter, density, location + " kg/m^3");
            verify(stocks, state, location);
        }
    }
}
} // namespace derivean::engine::test::planetChecks
