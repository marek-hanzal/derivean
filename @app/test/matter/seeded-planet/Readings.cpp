#include "../GravityReport.hpp"
#include "../hydrostatic/Projection.hpp"
#include "Panel.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <cstdio>

namespace derivean::application::test::seededPlanet {
using engine::test::compare;
using engine::test::require;
using gravity::checked;

namespace {
double ironKilograms(std::span<const world::ComponentMass> components) {
    const auto iron =
        std::ranges::find(components, simulation::thermodynamics::ironComponent, &world::ComponentMass::component);
    require(iron != components.end(), "S08 missing Fe in occupied point");
    return iron->kilograms;
}

Probe observe(const Panel& panel, SDL_Point site) {
    const auto position = onSection(site);
    const auto query = checked(world::readPosition(panel.matter, position));
    require(query.material && query.fields == panel.section.fields, "S08 probe outside committed section");
    const auto point = query.material->point;
    const auto& reading = state(panel, point);
    compare(reading.densityKilogramsPerCubicMeter, query.material->densityKilogramsPerCubicMeter,
            "S08 probe S04 vs S01 kg/m³");
    compare(reading.internalEnergyJoules, query.fields->internalEnergyJoules.at(point), "S08 probe S04 vs S01 J");
    require(std::ranges::find(panel.section.patches, point, &world::SectionPatch::point) != panel.section.patches.end(),
            "S08 probe volume missing from section");
    return {point, hydrostatic::findExitMeters(panel.matter, position, position, spanMeters)};
}

void describe(const Panel& panel, const Panel& control, std::size_t index) {
    const auto& fields = *panel.matter->fields;
    const auto name = index == 0 ? "S07" : std::format("S08 seed {}", seeds.at(index - 1));
    std::puts(std::format("{} | {} points, {} S01 bytes, {} patches", name, fields.extents.size(),
                          world::materialStorageBytes(fields), panel.section.patches.size())
                  .c_str());
    auto minimum = values(panel, control, panel.section.patches.front().point);
    auto maximum = minimum;
    for (const auto& patch : panel.section.patches) {
        const auto readings = values(panel, control, patch.point);
        for (std::size_t field = 0; field < readings.size(); ++field) {
            minimum[field] = std::min(minimum[field], readings[field]);
            maximum[field] = std::max(maximum[field], readings[field]);
        }
    }
    std::puts(std::format("  cut | Fe {:.8f} to {:.8f} %, {:.6f} to {:.6f} GPa, change {:+.6f} to {:+.6f} MPa",
                          minimum[0], maximum[0], minimum[1], maximum[1], minimum[2], maximum[2])
                  .c_str());
    for (std::size_t site = 0; site < sites.size(); ++site) {
        const auto [point, depth] = panel.probes[site];
        const auto [horizontal, lateral, vertical] = onSection(sites[site]);
        const auto [percent, pressure, change] = values(panel, control, point);
        const auto& reading = state(panel, point);
        const auto components = world::pointComponents(fields, point);
        std::puts(std::format("  {} ({}, {}, {}) m | depth {:.12g} m, point {}, {:.12g} kg Fe of {:.12g} kg, "
                              "{:.12g} % Fe, {:.12g} J, {:.12g} kg/m³, {:.12g} K, {:.12g} GPa, {:+.12g} MPa vs S07",
                              static_cast<char>('A' + site), horizontal, lateral, vertical, depth, point,
                              ironKilograms(components), world::componentMassKilograms(components), percent,
                              reading.internalEnergyJoules, reading.densityKilogramsPerCubicMeter,
                              reading.temperatureKelvin, pressure, change)
                      .c_str());
    }
}
} // namespace

const State& state(const Panel& panel, std::uint32_t point) {
    const auto* reading = simulation::thermal::stateAt(panel.states, panel.matter->fields, point);
    require(reading, "S08 no retained S04 state for the requested S01 point");
    return *reading;
}

std::array<double, fieldColumns.size()> values(const Panel& panel, const Panel& control, std::uint32_t point) {
    const auto components = world::pointComponents(*panel.matter->fields, point);
    const double pressure = state(panel, point).pressurePascals;
    return {100 * ironKilograms(components) / world::componentMassKilograms(components), pressure / 1e9,
            (pressure - state(control, point).pressurePascals) / 1e6};
}

Panel inspect(world::MatterView matter, std::vector<State> material) {
    const simulation::thermal::BeforeTransfer retained{std::make_shared<const std::vector<State>>(std::move(material))};
    const auto states = std::make_shared<const simulation::thermal::ThermodynamicReading>(matter->fields, retained);
    const auto horizontal = world::scaleVector(right, spanMeters);
    const auto vertical = world::scaleVector(up, spanMeters);
    const auto corner = world::scaleVector(world::addVectors(horizontal, vertical), -0.5);
    auto section = checked(world::readSection(matter, {corner, horizontal, vertical, false}));
    Panel panel{std::move(matter), states, checked(render::projectTemperatures(states)), std::move(section), {}};
    std::ranges::transform(sites, panel.probes.begin(), [&](SDL_Point site) {
        return observe(panel, site);
    });
    return panel;
}

void verifyComparison(const Comparison& panels) {
    const auto& control = panels.front();
    const auto& extents = control.matter->fields->extents;
    require(panels[1].matter->fields != panels[2].matter->fields, "S08 seeds share a committed inventory");
    for (std::size_t index = 0; index < panels.size(); ++index) {
        const auto& panel = panels[index];
        const auto& fields = panel.matter->fields;
        require(index == 0 || fields != control.matter->fields, "S08 expected separate committed inventories");
        require(std::ranges::equal(extents, fields->extents, std::ranges::equal_to{},
                                   &world::MaterialVolume::cornersMeters, &world::MaterialVolume::cornersMeters) &&
                    panel.section.patches == control.section.patches,
                "S08 geometry or point identity changed relative to S07");
        for (std::size_t site = 0; site < sites.size(); ++site) {
            compare(panel.probes[site].point, control.probes[site].point, "S08 same point as S07");
            compare(panel.probes[site].depthMeters, control.probes.front().depthMeters, "S08 same radial depth m");
        }
        describe(panel, control, index);
    }
}
} // namespace derivean::application::test::seededPlanet
