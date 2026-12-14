#include "SimulationTestSupport.hpp"
#include "hydrostatic-geometry/fn/ShellSurface.hpp"
#include "initial-mixing-exchange/fn/Exchange.hpp"
#include "initial-mixing-regions/fn/Propose.hpp"
#include "initial-mixing-regions/fn/Regions.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <format>

namespace derivean::simulation::test {
void checkTiedOffers(int& failures) {
    using namespace initialMixing;
    constexpr Settings settings{42, 1, 0.5};
    const auto centers = chooseCenters(settings.seed, 1).value();
    std::vector<world::MaterialPointInput> points;
    for (const auto& [first, second, third] : hydrostatic::unitShellSurface(0)) {
        points.push_back({{{world::Vector3Double{}, first, second, third}}, {}, 0, {}});
    }
    // Both donors have D = 1/4. Cross their weights so each offers the identical binary64 product.
    const double firstWeight = regionWeight(centers, 0.25, points[0].extent);
    const double secondWeight = regionWeight(centers, 0.25, points[2].extent);
    requireSimulationCondition(failures, firstWeight > 0 && secondWeight > 0 && firstWeight != secondWeight,
                               "two distinct positive regional weights on the unit icosahedron");
    std::vector<Inventory> inventories;
    for (std::size_t index = 0; index < points.size(); ++index) {
        const double iron = index == 0 ? 4 * secondWeight : index == 2 ? 4 * firstWeight : 0.;
        const double silicateEnergy = 10. + static_cast<double>(index);
        const double joules = iron + silicateEnergy;
        points[index].components = {{thermodynamics::ironComponent, iron}, {thermodynamics::forsteriteComponent, 1.}};
        points[index].internalEnergyJoules = joules;
        inventories.emplace_back(iron, 1., joules, 1., silicateEnergy);
    }

    const auto run = [&] {
        const auto fields = world::assembleMaterialFields(points, 1).value();
        auto requests = propose(*fields, inventories, settings).value();
        auto allocations = initialMixing::exchange(inventories, requests).value();
        return std::pair{std::move(requests), std::move(allocations)};
    };
    const auto [requests, allocations] = run();
    std::ranges::reverse(points);
    std::ranges::reverse(inventories);
    const auto [reversed, settled] = run();

    const auto original = [&](std::size_t index) {
        return points.size() - 1 - index;
    };
    requireSimulationCondition(failures, requests.size() > 2 && requests.size() == reversed.size(),
                               "both tied donors match multiple specific energies");
    for (std::size_t index = 0; index < requests.size(); ++index) {
        const auto& expected = requests[index];
        const auto& actual = reversed.at(index);
        requireSimulationCondition(
            failures,
            expected.ironSource == original(actual.ironSource) &&
                expected.silicateSource == original(actual.silicateSource) && expected.kilograms == actual.kilograms,
            std::format("pair {} expected {} to {} at {} kg, got {} to {} at {} kg", index, expected.ironSource,
                        expected.silicateSource, expected.kilograms, original(actual.ironSource),
                        original(actual.silicateSource), actual.kilograms)
                .c_str());
    }
    for (std::size_t index = 0; index < allocations.size(); ++index) {
        const auto& expected = allocations[index];
        const auto& actual = settled.at(original(index));
        requireSimulationCondition(
            failures,
            expected.ironKilograms == actual.ironKilograms && expected.silicateKilograms == actual.silicateKilograms &&
                expected.internalEnergyJoules == actual.internalEnergyJoules,
            std::format("point {} expected {} kg Fe, {} kg silicate, {} J, got {} kg, {} kg, {} J", index,
                        expected.ironKilograms, expected.silicateKilograms, expected.internalEnergyJoules,
                        actual.ironKilograms, actual.silicateKilograms, actual.internalEnergyJoules)
                .c_str());
    }
}
} // namespace derivean::simulation::test
