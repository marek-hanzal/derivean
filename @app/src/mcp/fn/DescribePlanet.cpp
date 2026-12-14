#include "mcp/fn/DescribePlanet.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "mcp/constant/PlanetLayers.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "mcp/schema/McpTools.hpp"
#include "planet/service/PlanetControl.hpp"
#include <stdexcept>

namespace derivean::application {
namespace {
using engine::planetRun::Phase;
using nlohmann::json;

const char* phaseName(Phase phase) {
    switch (phase) {
    case Phase::empty:
        return "empty";
    case Phase::initializing:
        return "initializing";
    case Phase::running:
        return "running";
    case Phase::pauseRequested:
        return "pauseRequested";
    case Phase::paused:
        return "paused";
    case Phase::failed:
        return "failed";
    }
    throw std::logic_error("Unknown planet run phase");
}

json describeView(const engine::planetView::View& view) {
    json data{{"longitudeRadians", view.longitudeRadians},
              {"latitudeRadians", view.latitudeRadians},
              {"zoom", view.zoom},
              {"section", view.section.has_value()},
              {"daylight", view.daylight}};
    for (const auto& [layer, name] : planetLayers) {
        if (layer == view.layer) {
            data["layer"] = name;
        }
    }
    if (view.selection) {
        data["positionMeters"] = coordinates(view.selection->positionMeters);
    }
    if (view.section) {
        data["sectionRight"] = coordinates(view.section->right);
        data["sectionUp"] = coordinates(view.section->up);
        const auto offset = view.section->offsetMeters;
        data["sectionOffsetMeters"] = {offset.horizontal, offset.vertical};
        data["sectionAngleRadians"] = view.section->angleRadians;
        data["sectionZoom"] = view.section->zoom;
    }
    return data;
}

void addTotals(json& data, const world::MaterialFields& fields) {
    world::CompensatedSum energy;
    for (double value : fields.internalEnergyJoules) {
        world::accumulate(energy, value);
    }
    data["massKilograms"] = world::componentMassKilograms(fields.components);
    data["internalEnergyJoules"] = world::combined(energy);
}
} // namespace

nlohmann::json describePlanet(const engine::planetRun::Status& status, const engine::planetView::View& view) {
    json data{{"worldAvailable", false}};
    if (status.phase == Phase::empty) {
        return data;
    }
    const auto& configuration = status.configuration;
    data["runIdentity"] = std::to_string(status.runIdentity);
    data["seed"] = std::to_string(configuration.seed);
    data["surfaceRefinements"] = configuration.surfaceRefinements;
    data["stepCount"] = std::to_string(configuration.stepCount);
    data["targetStep"] = std::to_string(status.targetStep);
    data["phase"] = phaseName(status.phase);
    if (!status.error.empty()) {
        data["error"] = status.error;
    }
    if (status.snapshot) {
        const auto& sample = *status.snapshot->sample;
        data["worldAvailable"] = true;
        data["initializationVersion"] = status.snapshot->version;
        data["revision"] = std::to_string(sample.matter->fields->revision);
        data["pointCount"] = sample.matter->fields->extents.size();
        data["step"] = std::to_string(sample.time.step);
        data["timeMode"] = sample.time.mode == simulation::time::TimeMode::DeepTime ? "deepTime" : "dayTime";
        data["elapsedSeconds"] = sample.time.elapsedSeconds.str();
        data["ageYears"] = engine::planetRun::ageYears(sample.time).str();
        data["view"] = describeView(view);
    }
    return data;
}

nlohmann::json describePlanetFrame(const PlanetFrame& frame) {
    auto data = describePlanet(frame.status, frame.view);
    data["inspectorVisible"] = frame.inspectorVisible;
    if (frame.projection) {
        data["aspectRatio"] = frame.aspectRatio;
        if (frame.projection->section) {
            const auto& scale = frame.projection->scale;
            data["scale"] = {{"minimum", scale.minimum}, {"maximum", scale.maximum}, {"unit", scale.unit}};
        }
        if (frame.projection->marker) {
            const auto marker = *frame.projection->marker;
            data["marker"] = {marker.horizontal, marker.vertical};
        }
    }
    if (frame.selection) {
        data["reading"] = describeReading(*frame.selection);
    }
    return data;
}

nlohmann::json describePlanetState(const McpTools& tools) {
    const auto status = tools.planet.read();
    auto data = describePlanet(status, tools.planet.view());
    data["headless"] = tools.headless;
    data["inspectorVisible"] = tools.planet.inspectorVisible();
    if (status.snapshot) {
        addTotals(data, *status.snapshot->sample->matter->fields);
        const auto* frame = tools.planet.presented();
        if (frame && frame->status.runIdentity == status.runIdentity && frame->status.snapshot) {
            data["presented"] = describePlanetFrame(*frame);
        }
    }
    return data;
}
} // namespace derivean::application
