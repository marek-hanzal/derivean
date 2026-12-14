#include "ProductionControl.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <array>

namespace derivean::engine::test {
simulation::hydrostatic::HydrostaticGeometry productionControlGeometry() {
    namespace thermal = simulation::thermodynamics;
    constexpr simulation::initialPlanet::Parameters initial;
    constexpr double shellMassKilograms = initial.massKilograms / 4;
    const std::array components{
        world::ComponentMass{thermal::ironComponent, shellMassKilograms * initial.ironMassFraction},
        world::ComponentMass{thermal::forsteriteComponent, shellMassKilograms * initial.silicateMassFraction}};
    const std::array laws{thermal::ironLaw(), thermal::forsteriteLaw()};
    const auto state = thermal::evaluateAtPressureAndTemperature(components, laws, 1e9, 1500);
    require(state.has_value(), "cannot prepare the S07 inventory control");
    const simulation::hydrostatic::GeometryLayer shell{components, state->volumeCubicMeters,
                                                       state->internalEnergyJoules};
    const std::array shells{shell, shell, shell, shell};
    auto geometry = simulation::hydrostatic::buildHydrostaticGeometry(shells, 0, 0);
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
