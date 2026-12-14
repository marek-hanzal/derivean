#include "ui/planet/fn/Inspector.hpp"
#include "globe/fn/DrawGlobe.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/LocalTerrainPresentation.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <numeric>

namespace derivean::application::ui {
namespace {
std::string row(std::string_view name, std::string_view value) {
    return std::format("<div class='split'><div>{}</div><div class='number'>{}</div></div>", name, value);
}

std::string group(std::string_view heading, const std::string& content) {
    return std::format("<div class='group'><div class='caption'>{}</div>{}</div>", heading, content);
}

std::string componentName(std::uint32_t component) {
    switch (component) {
    case simulation::thermodynamics::ironComponent:
        return "Iron";
    case simulation::thermodynamics::forsteriteComponent:
        return "Forsterite";
    default:
        return std::format("Component {}", component);
    }
}

std::string massShare(double part, double total) {
    if (total <= 0) {
        return "Unavailable";
    }
    const double percent = 100 * part / total;
    return percent != 0 && percent < 0.0001 ? std::format("{:.4g} %", percent) : std::format("{:.5f} %", percent);
}

std::string materialReport(const engine::planetView::Reading& reading) {
    if (!reading.material) {
        return group("Vacuum", "<div class='note'>No matter here. Depth and material properties do not apply.</div>");
    }
    if (!reading.state) {
        return group("Matter", "<div class='note'>Material state unavailable.</div>");
    }
    const auto& state = *reading.state;
    const auto& material = *reading.material;
    auto values = row("Sample volume", std::format("{:.6g} m³", material.volumeCubicMeters));
    values += row("Temperature", std::format("{:.8g} K", state.temperatureKelvin));
    values += row("Pressure", std::format("{:.8g} Pa", state.pressurePascals));
    values += row("Density", std::format("{:.8g} kg/m³", state.densityKilogramsPerCubicMeter));
    values += row("Mean gravity", reading.meanGravityMetersPerSecondSquared
                                      ? std::format("{:.7g} m/s²", *reading.meanGravityMetersPerSecondSquared)
                                      : "Unavailable");
    std::string composition;
    std::string phases;
    for (const auto& component : world::pointComponents(*reading.reference.fields, material.point)) {
        composition += row(componentName(component.component), massShare(component.kilograms, material.massKilograms));
    }
    for (const auto& component : state.components) {
        const auto name = componentName(component.component);
        phases += row(name + " solid", massShare(component.solidMassKilograms, material.massKilograms));
        phases += row(name + " liquid", massShare(component.liquidMassKilograms, material.massKilograms));
    }
    if (reading.liquidMassPercent) {
        phases += row("Total liquid", massShare(*reading.liquidMassPercent, 100));
    }
    return group(std::format("Material volume {}", material.point), values) +
           group("Composition · % of volume mass", composition.empty() ? "Unavailable" : composition) +
           group("Phases · % of volume mass", phases.empty() ? "Unavailable" : phases);
}

std::string positionRows(world::Vector3Double position) {
    auto values = row("X", std::format("{:.10g} m", position.coordinateX));
    values += row("Y", std::format("{:.10g} m", position.coordinateY));
    values += row("Z", std::format("{:.10g} m", position.coordinateZ));
    return values;
}

std::string positionReport(const engine::planetView::Reading& reading,
                           std::string_view heading = "Fixed position · planet axes") {
    auto values = positionRows(reading.positionMeters);
    values += row("Signed height", std::format("{:+.8g} m", reading.signedHeightMeters));
    values += row("Depth below surface", reading.depthMeters ? std::format("{:.8g} m", *reading.depthMeters) : "—");
    values += row("Local gravity", std::format("{:.7g} m/s²", reading.gravityMetersPerSecondSquared));
    values += row("Reference radius", std::format("{:.10g} m", reading.reference.radiusMeters));
    values += "<div class='note'>Height is zero on the equal-volume sphere around the center of mass. Depth starts at "
              "exposed matter.</div>";
    return group(heading, values);
}

std::string localTerrainReport(const LocalTerrainFrame& terrain) {
    auto values = row("Voxel edge", std::format("{:g} m", engine::voxelGrid::VoxelEdgeMeters));
    if (terrain.phase != LocalTerrainPhase::ready) {
        values += "<div class='note'>" + localTerrainStatus(terrain) + "</div>";
        if (!terrain.error.empty()) {
            values += "<div class='note'>" + Rml::StringUtilities::EncodeRml(terrain.error) + "</div>";
        }
    }
    if (!terrain.selection) {
        if (terrain.phase == LocalTerrainPhase::ready) {
            values += "<div class='note'>Click a voxel face to inspect it.</div>";
        }
        return group("Local terrain", values);
    }

    const auto& selection = *terrain.selection;
    const auto& voxel = selection.voxel;
    values += row("Selected voxel", std::format("{}, {}, {}", voxel.coordinateX, voxel.coordinateY, voxel.coordinateZ));
    values += row("Support", selection.hasVerifiedSupport ? "Verified" : "Unverified");
    auto report = group("Local terrain", values);
    if (terrain.reading) {
        report += positionReport(*terrain.reading, "Physical reading at selected face");
        report += materialReport(*terrain.reading);
    } else {
        report += group("Position at selected face", positionRows(selection.positionMeters) +
                                                         "<div class='note'>Physical reading unavailable.</div>");
    }
    return report;
}

std::string sectionTitle(Layer layer) {
    switch (layer) {
    case Layer::iron:
        return "Iron by mass";
    case Layer::temperature:
        return "Temperature";
    case Layer::pressure:
        return "Pressure";
    case Layer::density:
        return "Density";
    case Layer::liquid:
        return "Liquid by mass";
    case Layer::gravity:
        return "Mean gravity magnitude";
    }
    return {};
}
} // namespace

void displayScale(Rml::ElementDocument& document, const engine::planetView::Projection& projection,
                  const std::optional<engine::planetView::Reading>& reading) {
    const auto& scale = projection.scale;
    std::string value;
    if (reading && reading->material) {
        value = std::format("{:.8g} {}", projection.valuesByPoint.at(reading->material->point), scale.unit);
    } else if (reading) {
        value = "Vacuum";
    }
    label(document, "layerValue", value);
    show(document, "layerValue", !value.empty());
    auto& bar = element(document, "colors");
    const auto key =
        std::format("{} {} {} {}", static_cast<int>(scale.layer), scale.minimum, scale.maximum, scale.unit);
    if (bar.GetAttribute("scale", std::string{}) == key) {
        return;
    }
    bar.SetAttribute("scale", key);
    label(document, "legendTitle", std::format("{} · {}", sectionTitle(scale.layer), scale.unit));
    label(document, "low", std::format("{:.6g}", scale.minimum));
    label(document, "middle", std::format("{:.6g}", std::midpoint(scale.minimum, scale.maximum)));
    label(document, "high", std::format("{:.6g}", scale.maximum));
    std::string colors;
    constexpr int samples = 48;
    for (int index = 0; index < samples; ++index) {
        const auto sample = std::lerp(scale.minimum, scale.maximum, static_cast<double>(index) / (samples - 1));
        const auto color = render::sectionColor(scale, sample);
        const auto channel = [](float component) {
            return std::lround(255 * std::clamp(component, 0.0f, 1.0f));
        };
        colors += std::format("<div style='background-color: #{:02x}{:02x}{:02x}'></div>", channel(color.r),
                              channel(color.g), channel(color.b));
    }
    bar.SetInnerRML(colors);
}

void displayInspector(Rml::ElementDocument& document, const PlanetFrame& frame, bool interactive) {
    const auto& snapshot = *frame.status.snapshot;
    const auto& fields = *snapshot.sample->matter->fields;
    const bool localTerrain = frame.localTerrain != nullptr;
    const bool section = !localTerrain && frame.view.section.has_value();
    show(document, "surfaceControls", interactive && !localTerrain);
    show(document, "sectionControls", interactive && section);
    show(document, "depthControls", interactive && section && frame.selection.has_value());
    element(document, "surface").SetClass("chosen", !section);
    element(document, "section").SetClass("chosen", section);
    if (section) {
        label(document, "angle", std::format("{:.1f}°", frame.view.section->angleRadians * 180 / std::numbers::pi));
        for (std::size_t index = 0; index < layers.size(); ++index) {
            element(document, layerControls[index]).SetClass("chosen", frame.view.layer == layers[index]);
        }
    }
    std::string report;
    if (localTerrain) {
        report = localTerrainReport(*frame.localTerrain);
    } else if (frame.selection) {
        report = positionReport(*frame.selection) + materialReport(*frame.selection);
    } else {
        report = interactive
                     ? "<div class='note'>Click the planet to inspect a fixed position. Drag to see the far side.</div>"
                     : "<div class='note'>No position selected.</div>";
    }
    markup(document, "readings", report);
    auto planetDetails = row("Seed", std::to_string(frame.status.configuration.seed)) +
                         row("Mixing amplitude", std::format("{}", frame.status.configuration.mixingAmplitude)) +
                         row("Initial volumes", std::to_string(snapshot.initialPointCount)) +
                         row("Active volumes", std::to_string(fields.extents.size())) +
                         row("Run", std::to_string(frame.status.runIdentity)) +
                         row("Revision", std::to_string(fields.revision));
    if (frame.status.origin) {
        const auto& origin = *frame.status.origin;
        planetDetails += row("Loaded from", std::format("Run {} · Revision {}", origin.runIdentity, origin.revision));
    }
    markup(document, "runDetails", group("Planet", planetDetails));
}
} // namespace derivean::application::ui
