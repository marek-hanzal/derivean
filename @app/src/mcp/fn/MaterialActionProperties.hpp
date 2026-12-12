#pragma once

#include "mcp/schema/McpTools.hpp"

namespace derivean::application {

[[nodiscard]] inline nlohmann::json materialActionProperties(const McpTools& tools, bool coarsen) {
    using nlohmann::json;
    json properties{
        {"worldRunIdentifier", {{"type", "integer"}, {"minimum", 1}}},
        {"snapshotRevision", {{"type", "integer"}, {"minimum", 1}}},
        {"durationSeconds",
         {{"type", "number"}, {"minimum", tools.minimumStepSeconds}, {"maximum", tools.maximumStepSeconds}}},
    };
    json site{
        {"type", "object"},
        {"properties",
         {{"cellIndex", {{"type", "integer"}, {"minimum", 0}}},
          {"depthMeters", {{"type", "number"}, {"description", "Positive toward the centre."}}}}},
        {"required", {"cellIndex", "depthMeters"}},
        {"additionalProperties", false},
    };
    if (coarsen) {
        properties["volume"] = std::move(site);
    } else {
        for (const auto* angle : {"yawDegrees", "pitchDegrees", "rollDegrees"}) {
            site["properties"][angle] = {{"type", "number"}};
        }
        properties["transfer"] = {{"type", "object"},
                                  {"properties", {{"first", site}, {"second", site}}},
                                  {"required", {"first", "second"}},
                                  {"additionalProperties", false}};
    }
    return properties;
}

} // namespace derivean::application
