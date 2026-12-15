#include "ui/planet/fn/Inspector.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "planet-run/fn/AgeYears.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/InspectionRows.hpp"
#include "ui/planet/fn/PlanetForm.hpp"

#include <array>
#include <cmath>
#include <format>
#include <string>

namespace derivean::application::ui {
namespace {

using engine::planetRun::Phase;
using engine::planetView::Layer;

constexpr std::array<Layer, 7> orderedLayers{{
    Layer::natural,
    Layer::temperature,
    Layer::iron,
    Layer::pressure,
    Layer::density,
    Layer::liquid,
    Layer::gravity,
}};

constexpr std::array<const char*, 7> layerButtonIds{{
    "natural",
    "temperature",
    "iron",
    "pressure",
    "density",
    "liquid",
    "gravity",
}};

std::string formatPercent(double fraction) {
    return std::format("{:.2f}%", std::clamp(fraction, 0.0, 1.0) * 100.0);
}

} // namespace

const char* phaseLabel(const engine::planetRun::Status& status) noexcept {
    switch (status.phase) {
    case Phase::empty:
        return "No planet";
    case Phase::initializing:
        return "Initializing";
    case Phase::running:
        return "Running";
    case Phase::pauseRequested:
        return "Pausing";
    case Phase::paused:
        return status.snapshot && status.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime ? "Day Time"
                                                                                                            : "Paused";
    case Phase::failed:
        return "Stopped";
    }
    return "Paused";
}

void displayTimeline(Rml::ElementDocument& document, const PlanetFrame& frame, bool interactive) {
    const auto& status = frame.status;
    const bool available = status.snapshot != nullptr;
    const bool running = status.phase == Phase::running || status.phase == Phase::initializing;
    const bool paused = status.phase == Phase::paused || status.phase == Phase::failed;
    const bool dayTime = available && status.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime;
    const bool atDeepEnd =
        available && !dayTime && status.snapshot->sample->time.step == status.configuration.stepCount;

    label(document, "phase", phaseLabel(status));
    auto& phaseDot = element(document, "phaseDot");
    phaseDot.SetClass("running", running);
    phaseDot.SetClass("failed", status.phase == Phase::failed);
    phaseDot.SetClass("dayTime", dayTime);
    show(document, "ageSeparator", available);
    if (available) {
        const auto& time = status.snapshot->sample->time;
        label(document, "step", std::format("Step {} / {}", time.step, time.stepCount));
        label(document, "age", ageLabel(engine::planetRun::ageYears(time)));
        element(document, "elapsed").SetProperty("width", percentage(time.step, time.stepCount));
    } else {
        label(document, "step", "");
        label(document, "age", "");
        element(document, "elapsed").SetProperty("width", "0%");
    }

    const bool deepAdvanceReady = available && paused && !dayTime && !atDeepEnd;
    show(document, "one", !dayTime);
    show(document, "two", !dayTime);
    show(document, "five", !dayTime);
    element(document, "one").SetClass("inactive", !deepAdvanceReady);
    element(document, "two").SetClass("inactive", !deepAdvanceReady);
    element(document, "five").SetClass("inactive", !deepAdvanceReady);

    const bool canResume = available && paused && !dayTime && status.snapshot->sample->time.step < status.targetStep;
    show(document, "playback", running || canResume);
    label(document, "playback", running ? "Pause" : "Resume");

    show(document, "enterDayTime", atDeepEnd && paused);
    show(document, "oneSecond", dayTime && paused);
    const bool showTargetControls = interactive && available && !dayTime;
    show(document, "targetControls", showTargetControls);
    show(document, "targetDivider", showTargetControls);
    updateRunToButtonState(document, status);
}

void displayScale(Rml::ElementDocument& document, const PlanetFrame& frame) {
    const auto* layer = frame.surfaceMap ? render::world::selectPlanetSurfaceMapLayer(
                                               *frame.surfaceMap, engine::planetView::toOverlayMode(frame.view.layer))
                                         : nullptr;
    show(document, "legend", layer != nullptr);
    if (!layer) {
        return;
    }
    const std::string title = layer->unit.empty() ? layer->label : std::format("{} ({})", layer->label, layer->unit);
    label(document, "legendTitle", title);
    label(document, "low", std::format("{:.4g}", layer->minimumValue));
    label(document, "middle", std::format("{:.4g}", 0.5 * (layer->minimumValue + layer->maximumValue)));
    label(document, "high", std::format("{:.4g}", layer->maximumValue));

    std::string selectedValue;
    if (frame.selection && frame.selection->occupied) {
        const auto& reading = *frame.selection;
        switch (frame.view.layer) {
        case Layer::temperature:
            selectedValue = std::format("Selected: {:.1f} K", reading.temperatureKelvin);
            break;
        case Layer::iron:
            selectedValue = std::format("Selected: {}", formatPercent(reading.ironMassFraction));
            break;
        case Layer::pressure:
            selectedValue = std::format("Selected: {:.3g} GPa", reading.pressurePascals * 1.0e-9);
            break;
        case Layer::density:
            selectedValue = std::format("Selected: {:.1f} kg/m³", reading.densityKilogramsPerCubicMeter);
            break;
        case Layer::liquid:
            selectedValue = std::format("Selected: {}", formatPercent(reading.liquidMassFraction));
            break;
        case Layer::gravity:
            selectedValue = std::format("Selected: {:.3f} m/s²", reading.gravityMetersPerSecondSquared);
            break;
        case Layer::natural:
            break;
        }
    }
    label(document, "layerValue", selectedValue);

    std::string swatches;
    constexpr int swatchCount = 16;
    const auto& colors = layer->colorsAndScalars;
    for (int index = 0; index < swatchCount && !colors.empty(); ++index) {
        const float fraction = static_cast<float>(index) / static_cast<float>(swatchCount - 1);
        const auto sampleColor = [&](double f) {
            const double clamped = std::clamp(f, 0.0, 1.0);
            const auto r = static_cast<int>(std::lround(std::clamp(clamped * 240.0 + 15.0, 0.0, 255.0)));
            const auto g = static_cast<int>(
                std::lround(std::clamp((1.0 - std::abs(clamped - 0.5) * 1.8) * 180.0 + 30.0, 0.0, 255.0)));
            const auto b = static_cast<int>(std::lround(std::clamp((1.0 - clamped) * 190.0 + 40.0, 0.0, 255.0)));
            return std::format("<div style='background-color: rgb({},{},{});'></div>", r, g, b);
        };
        swatches += sampleColor(fraction);
    }
    markup(document, "colors", swatches);
}

void displayInspector(Rml::ElementDocument& document, const PlanetFrame& frame, bool interactive) {
    const auto& snapshot = *frame.status.snapshot;
    const auto& fields = *snapshot.sample->matter->fields;

    const bool inThreeDimensionalSurface = frame.surface.active && !frame.surface.flatMap;
    show(document, "surfaceControls", interactive);
    show(document, "layerControls", interactive && !inThreeDimensionalSurface);
    show(document, "depthControls", interactive && !inThreeDimensionalSurface && frame.selection.has_value());
    updateDepthButtonState(document);
    element(document, "globeMode")
        .SetClass("chosen", frame.surface.active ? !frame.surface.flatMap : !frame.view.flatMap);
    element(document, "mapMode").SetClass("chosen", frame.surface.active ? frame.surface.flatMap : frame.view.flatMap);
    label(document, "globeMode", frame.surface.active ? "3D Surface" : "Globe");
    for (std::size_t index = 0U; index < orderedLayers.size(); ++index) {
        element(document, layerButtonIds[index]).SetClass("chosen", frame.view.layer == orderedLayers[index]);
    }

    std::string report;
    if (frame.surface.active) {
        std::string surfaceRows;
        surfaceRows += row("Mode", frame.surface.explorer.flying ? "Flying" : "Walking (Jolt)");
        surfaceRows += row("Altitude", std::format("{:.2f} m", frame.surface.explorer.altitudeMeters));
        surfaceRows += row("Ground elevation", std::format("{:.2f} m", frame.surface.groundElevationMeters));
        surfaceRows += row("Cruise speed", std::format("{:.1f} m/s", frame.surface.cruiseMetersPerSecond));
        surfaceRows += row("Streamed chunks", std::to_string(frame.surface.chunkStream.chunks.size()));
        report += group("Surface Explorer", surfaceRows);
    }
    if (frame.selection) {
        const auto& reading = *frame.selection;
        std::string locationRows;
        locationRows += row("Latitude / Longitude",
                            std::format("{:.2f}° / {:.2f}°", reading.latitudeDegrees, reading.longitudeDegrees));
        locationRows += row("Region", reading.isCentralCore ? "Central inner core"
                                                            : std::format("Column {} · Layer {}", reading.columnIndex,
                                                                          reading.layerIndex));
        locationRows += row("Radius", std::format("{:.3f} km", reading.radiusMeters * 1.0e-3));
        locationRows += row("Depth", std::format("{:.3f} km", reading.depthBelowSurfaceMeters * 1.0e-3));
        locationRows += row("Gravity", std::format("{:.3f} m/s²", reading.gravityMetersPerSecondSquared));
        report += group("Location", locationRows);

        if (reading.occupied) {
            std::string materialRows;
            materialRows += row("Temperature", std::format("{:.1f} K", reading.temperatureKelvin));
            materialRows += row("Pressure", std::format("{:.3f} GPa", reading.pressurePascals * 1.0e-9));
            materialRows += row("Density", std::format("{:.1f} kg/m³", reading.densityKilogramsPerCubicMeter));
            materialRows += row("Liquid melt", formatPercent(reading.liquidMassFraction));
            for (const auto& component : reading.components) {
                const double mass = component.solidMassKilograms + component.liquidMassKilograms;
                materialRows += row(componentName(component.component),
                                    reading.massKilograms > 0.0 ? formatPercent(mass / reading.massKilograms) : "0%");
            }
            report += group("Material", materialRows);
        } else {
            report += group("Material", "<div class='note'>Vacuum outside the planetary surface.</div>");
        }
    } else {
        report = interactive ? "<div class='note'>Click the planet to inspect any Voronoi column. Drag to orbit.</div>"
                             : "<div class='note'>No column selected.</div>";
    }
    markup(document, "readings", report);

    const std::uint32_t columnCount = fields.grid ? fields.grid->totalCellCount : 0U;
    std::string planetDetails =
        row("Seed", std::to_string(frame.status.configuration.seed)) +
        row("Voronoi columns", std::to_string(columnCount)) +
        row("Radial shells", std::format("{} + core ({} cells)", fields.radialLayerCount, world::cellCount(fields))) +
        row("Mean radius", std::format("{:.2f} km", snapshot.reference.meanSurfaceRadiusMeters * 1.0e-3)) +
        row("Mixing amplitude", std::format("{:g}", frame.status.configuration.mixingAmplitude)) +
        row("Run / Revision", std::format("{} · {}", frame.status.runIdentity, fields.revision));
    if (frame.status.origin) {
        planetDetails += row("Loaded from", std::format("Run {} · Rev {}", frame.status.origin->runIdentity,
                                                        frame.status.origin->revision));
    }
    markup(document, "runDetails", group("Planet", planetDetails));
}

} // namespace derivean::application::ui
