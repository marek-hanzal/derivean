#include "../GravityReport.hpp"
#include "../hydrostatic/Projection.hpp"
#include "Panel.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "section/fn/ThermalColor.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <cstdio>
#include <limits>

namespace derivean::application::test::initialPlanet {
namespace {
using engine::test::compare;
using engine::test::require;
using gravity::checked;
using namespace simulation::thermodynamics;

Probe observe(const engine::hydrostatic::Initialization& planet, const simulation::thermal::ThermodynamicView& states,
              double distanceMeters, std::size_t layer) {
    const auto reading = checked(world::readPosition(planet.sample->matter, {distanceMeters, 0, 0}));
    const auto location = std::format("S07 +X {:.12g} m", distanceMeters);
    require(reading.material.has_value(), location + " missing occupied point");
    const auto& point = *reading.material;
    const auto* state = simulation::thermal::stateAt(states, reading.fields, point.point);
    require(state && state->components.size() == 2 && state->pressurePascals > 0,
            location + " missing compressed mixture in committed volumes");
    compare(planet.layerByPoint.at(point.point), layer, location + " shell");
    compare(state->densityKilogramsPerCubicMeter, point.densityKilogramsPerCubicMeter, location + " kg/m³");
    compare(state->internalEnergyJoules, reading.fields->internalEnergyJoules.at(point.point), location + " J");
    const auto components = world::pointComponents(*reading.fields, point.point);
    const auto fraction = [&](std::uint32_t component) {
        const auto stock = std::ranges::find(components, component, &world::ComponentMass::component);
        const auto phase = std::ranges::find(state->components, component, &ComponentPhases::component);
        require(stock != components.end() && stock->kilograms > 0 && phase != state->components.end(),
                location + " missing component " + std::to_string(component));
        compare(phase->solidMassKilograms + phase->liquidMassKilograms, stock->kilograms,
                std::format("{} component {} kg", location, component),
                8 * std::numeric_limits<double>::epsilon() * stock->kilograms);
        return phase->liquidMassKilograms / stock->kilograms;
    };
    const auto iron = fraction(ironComponent);
    const auto silicate = fraction(forsteriteComponent);
    std::puts(std::format("{} | point {}, shell {}, {:.12g} K, {:.12g} Pa, {:.12g} kg/m³, {:.12g} J/kg | liquid "
                          "mass fractions Fe {:.12g}, Mg2SiO4 {:.12g}",
                          location, point.point, layer, state->temperatureKelvin, state->pressurePascals,
                          state->densityKilogramsPerCubicMeter, state->internalEnergyJoules / point.massKilograms, iron,
                          silicate)
                  .c_str());
    return {point.point,
            distanceMeters,
            state->temperatureKelvin,
            state->pressurePascals,
            state->densityKilogramsPerCubicMeter,
            iron,
            silicate};
}
} // namespace

Panel inspect(engine::initialPlanet::Initialization&& result, double metersPerPixel) {
    auto& planet = result.planet;
    const auto& matter = planet.sample->matter;
    const auto states = hydrostatic::retainedStates(planet);
    const auto radius = hydrostatic::volumeRadiusMeters(planet);
    const double surface = hydrostatic::findBoundaryMeters(matter, {1, 0}, 132 * metersPerPixel);
    compare(planet.radial.diagnostics.surfacePressurePascals, 0, "S07 free boundary pressure Pa");
    std::puts(std::format("S07 {:.0f} K potential | {} volumes, {} bytes in S01 fields, {:.12g} m equivalent radius, "
                          "{:.12g} J internal, {:.12g} J gravity, {:.12g} maximum relative force residual",
                          result.parameters.potentialTemperatureKelvin, matter->fields->extents.size(),
                          world::materialStorageBytes(*matter->fields), radius, result.balance.internalEnergyJoules,
                          result.balance.gravitationalEnergyJoules,
                          planet.balance.diagnostics.maximumRelativeForceResidual)
                  .c_str());

    // A, B and C coincide in both rows. D is the last representable occupied distance on this ray.
    return {matter,
            checked(render::projectTemperatures(states)),
            result.balance,
            result.parameters.potentialTemperatureKelvin,
            radius,
            {observe(planet, states, 0, 0), observe(planet, states, 44 * metersPerPixel, 1),
             observe(planet, states, 74 * metersPerPixel, 2), observe(planet, states, surface, 3)}};
}
} // namespace derivean::application::test::initialPlanet
