#include "ProductionControl.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <array>

namespace derivean::engine::test {
simulation::hydrostatic::HydrostaticGeometry productionControlGeometry(unsigned surfaceRefinements) {
    namespace thermal = simulation::thermodynamics;
    constexpr simulation::initialPlanet::Parameters initial;
    // The control supplies its own four mass shares, pressure and temperature independently of S07.
    const std::array laws{thermal::ironLaw(), thermal::forsteriteLaw()};
    constexpr std::array shellShares{1, 7, 19, 37};
    std::array<std::array<world::ComponentMass, 2>, shellShares.size()> components;
    std::array<simulation::hydrostatic::GeometryLayer, shellShares.size()> shells;
    for (std::size_t layer = 0; layer < shells.size(); ++layer) {
        const double massKilograms = initial.massKilograms * shellShares[layer] / 64;
        components[layer] = {
            world::ComponentMass{thermal::ironComponent, massKilograms * initial.ironMassFraction},
            world::ComponentMass{thermal::forsteriteComponent, massKilograms * initial.silicateMassFraction}};
        const auto state = thermal::evaluateAtPressureAndTemperature(components[layer], laws, 1e9, 1500);
        require(state.has_value(), "cannot prepare the S07 inventory control");
        shells[layer] = {components[layer], state->volumeCubicMeters, state->internalEnergyJoules};
    }
    auto geometry = simulation::hydrostatic::buildHydrostaticGeometry(shells, surfaceRefinements, 0);
    require(geometry.has_value(), "cannot build the four-layer production geometry control");
    return std::move(*geometry);
}

planetRun::Status captureWithFields(planetRun::Status status, std::shared_ptr<const world::MaterialFields> fields) {
    auto snapshot = std::make_shared<planetRun::Snapshot>(*status.snapshot);
    auto sample = std::make_shared<seededPlanet::Store::Sample>(*snapshot->sample);
    auto matter = std::make_shared<world::MatterSnapshot>(*sample->matter);
    matter->fields = std::move(fields);
    sample->matter = std::move(matter);
    snapshot->sample = std::move(sample);
    status.snapshot = std::move(snapshot);
    return status;
}
} // namespace derivean::engine::test
