#include "mcp/fn/DescribePlanet.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "mcp/constant/PlanetLayers.hpp"
#include "mcp/fn/DescribeLocalTerrain.hpp"
#include "mcp/fn/DescribePlanetBoundary.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "mcp/schema/McpTools.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/PlanetControl.hpp"
#include <stdexcept>

namespace derivean::application {
namespace {
using engine::planetRun::Phase;
using engine::planetStorage::Operation;
using engine::planetStorage::OperationKind;
using engine::planetStorage::OperationPhase;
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

const char* operationPhaseName(OperationPhase phase) {
    switch (phase) {
    case OperationPhase::pending:
        return "pending";
    case OperationPhase::succeeded:
        return "succeeded";
    case OperationPhase::failed:
        return "failed";
    }
    throw std::logic_error("Unknown planet storage phase");
}

json describeStorage(const Operation& operation) {
    json data{{"operationNumber", std::to_string(operation.number)},
              {"kind", operation.kind == OperationKind::save ? "save" : "load"},
              {"phase", operationPhaseName(operation.phase)}};
    if (operation.revision) {
        data["boundary"] = describeBoundary(*operation.revision);
    }
    if (operation.byteCount) {
        data["byteCount"] = std::to_string(*operation.byteCount);
    }
    if (!operation.error.empty()) {
        data["error"] = operation.error;
    }
    return data;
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
    data["mixingAmplitude"] = configuration.mixingAmplitude;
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
        data.update(describeBoundary(engine::planetRun::describeRevision(*status.snapshot)));
        data["initialPointCount"] = status.snapshot->initialPointCount;
        data["pointCount"] = sample.matter->fields->extents.size();
        data["view"] = describeView(view);
        if (status.origin) {
            data["origin"] = describeBoundary(*status.origin);
        }
    }
    return data;
}

nlohmann::json describePlanetFrame(const PlanetFrame& frame, std::optional<std::uint64_t> frameNumber) {
    auto data = describePlanet(frame.status, frame.view);
    data["inspectorVisible"] = frame.inspectorVisible;
    if (frameNumber && (frame.localTerrain || frame.mapObserver)) {
        data["frameNumber"] = std::to_string(*frameNumber);
    }
    if (frame.localTerrain) {
        data["localTerrain"] = describeLocalTerrain(*frame.localTerrain);
        data["aspectRatio"] = frame.aspectRatio;
        data["viewport"] = {{"x", frame.viewport.x},
                            {"y", frame.viewport.y},
                            {"width", frame.viewport.w},
                            {"height", frame.viewport.h}};
    }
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
        if (!frame.localTerrain && frame.view.selection) {
            addTrackedMaterial(data, *frame.view.selection, *frame.selection);
        }
        addNeighborhoodReadings(data, *frame.selection);
    }
    if (frame.neighborhoodError) {
        data["neighborhoodError"] = *frame.neighborhoodError;
    }
    return data;
}

nlohmann::json describePlanetState(const McpTools& tools) {
    const auto [status, operation] = tools.planet.readWithStorage();
    auto data = describePlanet(status, tools.planet.view());
    if (operation) {
        data["storage"] = describeStorage(*operation);
    }
    data["headless"] = tools.headless;
    data["inspectorVisible"] = tools.planet.inspectorVisible();
    if (status.snapshot) {
        addTotals(data, *status.snapshot->sample->matter->fields);
        if (const auto local = tools.planet.localTerrain()) {
            data["localTerrain"] = describeLocalTerrain(*local);
        }
        if (!tools.planet.flightError().empty()) {
            data["flightError"] = tools.planet.flightError();
        }
        if (const auto& flight = tools.planet.surfaceFlight()) {
            auto& receipt = data["surfaceFlight"];
            receipt = describeBoundary(flight->target.revision);
            receipt["requestNumber"] = std::to_string(flight->requestNumber);
            receipt["frameNumber"] = std::to_string(flight->frameNumber);
            receipt["originMeters"] = coordinates(flight->ray.originMeters);
            receipt["direction"] = coordinates(flight->ray.direction);
            receipt["positionMeters"] = coordinates(flight->target.crossing.positionMeters);
            receipt["eyeMeters"] = coordinates(flight->target.flight.eyeMeters);
            receipt["phase"] = flight->arrival         ? "prepared"
                               : flight->source        ? "pending"
                               : flight->error.empty() ? "presented"
                                                       : "rejected";
            if (!flight->error.empty()) {
                receipt["error"] = flight->error;
            }
        }
        const auto* frame = tools.planet.presented();
        if (frame && frame->status.runIdentity == status.runIdentity && frame->status.snapshot) {
            data["presented"] = describePlanetFrame(*frame, tools.planet.presentedFrameNumber());
        }
    }
    return data;
}
} // namespace derivean::application
