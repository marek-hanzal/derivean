#include "SectionImage.hpp"
#include "SectionReport.hpp"
#include "ThermalPanel.hpp"
#include "ThermalViews.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "matter/ControlVolumes.hpp"
#include "section/fn/ProjectThermalSurface.hpp"
#include "section/fn/ThermalColor.hpp"
#include "thermodynamic-graph/ThermalCycle.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <cstdio>
#include <limits>

namespace derivean::application::test {
namespace {
using engine::test::compare;
using engine::test::require;
using namespace simulation::thermodynamics;

std::string componentName(std::uint32_t component) {
    if (component == ironComponent) {
        return "Fe";
    }
    if (component == forsteriteComponent) {
        return "Mg2SiO4";
    }
    return std::format("#{}", component);
}

ThermalPanel inspectProbe(const engine::test::ThermalFrame& reading, const world::SectionReading& section) {
    const auto probe = world::readPosition(reading.matter, {0.37, 0.5, 0.61}).value();
    require(probe.fields == section.fields && probe.material.has_value(), "probe outside the committed section");
    const auto& point = *probe.material;
    require(std::ranges::contains(section.patches, point.point, &world::SectionPatch::point),
            "heated material point absent from the section");
    const auto* state = reading.stateAt(probe.fields, point.point);
    require(state && state->purpose == EvaluationPurpose::occupiedVolume, "missing occupied probe state");
    const auto ingredients = world::pointComponents(*probe.fields, point.point);
    const auto revision = probe.fields->revision;
    const auto label = std::format("revision {} point {}", revision, point.point);
    // These are the committed inputs to the inverse solve, retained exactly as in the graph checks.
    compare(state->densityKilogramsPerCubicMeter, point.densityKilogramsPerCubicMeter, label + " kg/m³");
    compare(state->volumeCubicMeters, point.volumeCubicMeters, label + " m³");
    const double energy = probe.fields->internalEnergyJoules.at(point.point);
    compare(state->internalEnergyJoules, energy, label + " J");
    std::puts(std::format("S04 {} | T {:.9g} K, p {:.9g} Pa, density {:.9g} kg/m³, V {:.9g} m³, U {:.12g} J", label,
                          state->temperatureKelvin, state->pressurePascals, state->densityKilogramsPerCubicMeter,
                          state->volumeCubicMeters, energy)
                  .c_str());

    double liquidMass = 0;
    double liquidVolume = 0;
    double totalVolume = 0;
    std::string composition;
    require(ingredients.size() == state->components.size(), "incomplete phase inventory");
    for (const auto& ingredient : ingredients) {
        const auto phase = std::ranges::find(state->components, ingredient.component, &ComponentPhases::component);
        require(phase != state->components.end(), "missing phase amounts at probe");
        const auto name = componentName(ingredient.component);
        compare(phase->solidMassKilograms + phase->liquidMassKilograms, ingredient.kilograms,
                std::format("{} {} kg", label, name),
                8 * std::numeric_limits<double>::epsilon() * ingredient.kilograms);
        liquidMass += phase->liquidMassKilograms;
        liquidVolume += phase->liquidVolumeCubicMeters;
        totalVolume += phase->solidVolumeCubicMeters + phase->liquidVolumeCubicMeters;
        composition += std::format("{}{:.3g}% {}", composition.empty() ? "" : "  ",
                                   100 * ingredient.kilograms / point.massKilograms, name);
        std::puts(std::format("  {} {:.12g} kg | solid {:.12g} kg, {:.12g} m³ | liquid {:.12g} kg, {:.12g} m³", name,
                              ingredient.kilograms, phase->solidMassKilograms, phase->solidVolumeCubicMeters,
                              phase->liquidMassKilograms, phase->liquidVolumeCubicMeters)
                      .c_str());
    }
    // The independently recovered phase volumes may carry the residual of the joint solve.
    compare(totalVolume, point.volumeCubicMeters, label + " phase volumes m³", point.volumeCubicMeters * 1e-6);
    return {revision,
            state->temperatureKelvin,
            state->pressurePascals,
            state->densityKilogramsPerCubicMeter,
            liquidMass / point.massKilograms,
            liquidVolume / totalVolume,
            composition};
}

int addViews(SectionImage& image, const world::MatterView& matter, const render::ThermalProjection& projection,
             const world::SectionReading& section, int left) {
    const auto appendView = [&](const render::OrthographicView& view, SDL_Rect rectangle) {
        auto result = render::projectThermalSurface(projection, sampleLighting, view, rectangle);
        require(result.has_value(), result ? "" : result.error());
        image.surfaces.push_back(std::move(*result));
    };
    appendView(obliqueView, {left, 202, 402, 320});
    appendView(overheadView, {left + 230, 552, 128, 128});
    const auto triangles = render::projectThermalSection(projection, sampleLighting, section,
                                                         {static_cast<float>(left + 38), 552, 128, 128});
    require(triangles.has_value(), triangles ? "" : triangles.error());
    image.triangles.append_range(*triangles);

    const auto witness = [&](int column, int row, world::Vector3Double position, world::Vector3Double outward) {
        const auto found = world::readPosition(matter, position).value();
        require(found.fields == projection.fields && found.material.has_value(), "missing thermal pixel witness");
        const auto color =
            render::thermalColor(projection.blackbodyRadiances.at(found.material->point), sampleLighting, outward)
                .value();
        const auto channel = [](float encoded) {
            return static_cast<int>(std::lround(255 * encoded));
        };
        image.witnesses.push_back({left + column, row, channel(color.r), channel(color.g), channel(color.b)});
        return channel(color.r);
    };
    // Interior probes of the three known faces of this metre-scale control.
    witness(156, 365, {0.5, 0.001, 0.625}, {0, -1, 0});
    witness(294, 616, {0.5, 0.5, 0.999}, {0, 0, 1});
    witness(85, 602, {0.37, 0.5, 0.61}, {0, -1, 0});
    image.witnesses.push_back({left + 85, 632, 12, 16, 21});
    return witness(290, 352, {0.999, 0.5, 0.625}, {1, 0, 0});
}
} // namespace

bool saveThermalCycle(const char* destination) {
    const auto readings = engine::test::runThermalCycle();
    SectionImage image;
    std::array<ThermalPanel, 3> panels{};
    std::array<int, 3> darkRed{};
    std::vector<world::SectionPatch> geometry;
    for (std::size_t index = 0; index < readings.size(); ++index) {
        const auto& reading = readings[index];
        const auto section = world::readSection(reading.matter, simulation::test::frontSection(1, 0.5));
        require(section.has_value(), section ? "" : section.error());
        const auto projection = render::projectTemperatures(reading.readings);
        require(projection.has_value(), projection ? "" : projection.error());
        if (index == 0) {
            geometry = section->patches;
        }
        require(geometry == section->patches, "thermal cycle changed section geometry");
        panels[index] = inspectProbe(reading, *section);
        darkRed[index] = addViews(image, reading.matter, *projection, *section, 64 + 448 * static_cast<int>(index));
    }
    const auto& [before, melting, after] = panels;
    require(before.revision < melting.revision && melting.revision < after.revision,
            "cycle frames must follow committed revisions");
    require(melting.liquidMassFraction > before.liquidMassFraction &&
                melting.liquidMassFraction > after.liquidMassFraction && melting.liquidMassFraction < 1,
            "expected partial melting followed by cooling");
    require(
        darkRed[1] > std::max(darkRed[0], darkRed[2]) + 2,
        std::format("unlit red change must exceed readback tolerance: {}, {}, {}", darkRed[0], darkRed[1], darkRed[2]));
    image.labels = thermalLabels(panels);
    return saveSectionImage(image, destination);
}
} // namespace derivean::application::test
