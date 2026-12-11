#include "mcp/fn/ListMcpTools.hpp"

#include "planet-cell-mcp/constant/PlanetCellMcpLimits.hpp"
#include "planet-cell-mcp/constant/PlanetCellQueryFieldDescriptors.hpp"
#include "planet-event-mcp/constant/PlanetEventMcpLimits.hpp"

#include "planet-view-mcp/fn/PlanetViewMcp.hpp"
#include <cstdint>
#include <limits>
#include <string>
#include <utility>

namespace derivean::application {
namespace {

using nlohmann::json;

json buildToolDefinition(const char* name, std::string description, json properties = json::object(),
                         json required = json::array()) {
    return {
        {"name", name},
        {"description", std::move(description)},
        {"inputSchema",
         {{"type", "object"},
          {"properties", std::move(properties)},
          {"required", std::move(required)},
          {"additionalProperties", false}}},
    };
}

} // namespace

nlohmann::json listMcpTools(const McpTools& tools) {
    auto definitions = json::array({
        buildToolDefinition(
            "game_get_state",
            std::string(
                "Read the accepted scene state and physical measurements in SI units. "
                "worldRunIdentifier and snapshotRevision uniquely identify the confirmed physical snapshot across "
                "all MCP queries. elapsedClock ({epochSeconds, localSeconds}) is the authoritative accepted split "
                "time and targetClock is the authoritative queued split target while computing; elapsedSeconds and "
                "targetSeconds are legacy scalar approximations (~32 s resolution at 4.568 Gyr). Poll until computing "
                "ends after a step. ") +
                tools.readingsDescription),
        buildToolDefinition(
            "game_step",
            "Pause live time and request one atomic tick. Returns the confirmed state and pending target. "
            "Poll game_get_state until complete before sending another step.",
            {{"seconds",
              {{"type", "number"},
               {"minimum", tools.minimumStepSeconds},
               {"maximum", tools.maximumStepSeconds},
               {"description", "Duration to advance, in simulation seconds."}}}},
            {"seconds"}),
        buildToolDefinition(
            "game_set_running", "Set live time on or off. Pausing lets any already queued planet step finish.",
            {{"running", {{"type", "boolean"}, {"description", "True to run, false to pause."}}}}, {"running"}),
        buildToolDefinition(
            "game_reset",
            "Cancel pending work, start a new worldRunIdentifier, and reset the simulation clock to zero, paused, "
            "preserving the selected initial seed. Returns the resulting scene state."),
    });
    if (tools.setView) {
        definitions.push_back(buildToolDefinition(
            "game_set_view",
            "Set globe, flat map or surface. Layer and Voronoi, vector and edge options open the map. "
            "Unspecified settings persist. HUD can be shown only in a window. No tick. Use game_screenshot to inspect.",
            planetViewProperties()));
    }
    if (tools.screenshot) {
        definitions.push_back(buildToolDefinition(
            "game_screenshot",
            "Save the last presented game frame with its current HUD or render the confirmed headless state on demand. "
            "Returns a local PNG path, worldRunIdentifier, snapshotRevision and elapsedClock. The last eight PNGs are "
            "kept until exit. Never advances time."));
    }
    if (tools.findPlanetEvents) {
        definitions.push_back(buildToolDefinition(
            "game_find_planet_events",
            "Find tectonic plate-boundary fractures and terrain elevation steps in the last accepted planetary "
            "snapshot. Filters crust_fracture on unrounded annual relative fault slip in metres and "
            "terrain_movement on the reported quantized voxel elevation step in metres. Replies include "
            "worldRunIdentifier, snapshotRevision, authoritative observedClock "
            "({epochSeconds, localSeconds}) alongside legacy scalar observedAtSeconds, plus stable site identifiers "
            "within the seed, geographic coordinates, lithosphere depth, and the current signed voxel step.",
            {{"minimumDisplacementMeters",
              {{"type", "number"}, {"minimum", 0.0}, {"default", defaultEventMinimumDisplacementMeters}}},
             {"kind", {{"type", "string"}, {"enum", {"crust_fracture", "terrain_movement"}}}}}));
    }
    if (tools.readPlanetCell) {
        json cellLookupDefinition = buildToolDefinition(
            "game_get_planet_cell",
            "Inspect one authoritative secular-thermal SCVT cell from the latest confirmed snapshot by either "
            "cellIndex or (latitudeDegrees, longitudeDegrees). Returns worldRunIdentifier, snapshotRevision, "
            "observedClock, raw SI physical cell fields, local east/north/horizontal/upwelling velocities, and "
            "immediate Voronoi neighbors with shared edge metrics, state differences, and outward edge velocities.",
            {{"cellIndex",
              {{"type", "integer"},
               {"minimum", 0},
               {"maximum", std::numeric_limits<std::uint32_t>::max()},
               {"description", "Zero-based authoritative secular SCVT cell index (exclusive with coordinates)."}}},
             {"latitudeDegrees",
              {{"type", "number"},
               {"minimum", -90.0},
               {"maximum", 90.0},
               {"description", "Geographic latitude in degrees [-90, 90] (requires longitudeDegrees)."}}},
             {"longitudeDegrees",
              {{"type", "number"},
               {"minimum", -180.0},
               {"maximum", 180.0},
               {"description",
                "East-positive geographic longitude in degrees [-180, 180] (requires latitudeDegrees)."}}}});
        cellLookupDefinition["inputSchema"]["oneOf"] = json::array({
            {{"required", json::array({"cellIndex"})},
             {"not",
              {{"anyOf", json::array({
                             {{"required", json::array({"latitudeDegrees"})}},
                             {{"required", json::array({"longitudeDegrees"})}},
                         })}}}},
            {{"required", json::array({"latitudeDegrees", "longitudeDegrees"})},
             {"not", {{"required", json::array({"cellIndex"})}}}},
        });
        definitions.push_back(std::move(cellLookupDefinition));
    }
    if (tools.queryPlanetCells) {
        auto fieldNames = json::array();
        for (const auto& descriptor : planetCellQueryFieldDescriptors) {
            fieldNames.push_back(std::string(descriptor.name));
        }
        definitions.push_back(buildToolDefinition(
            "game_query_planet_cells",
            "Compute area-weighted statistics (minimum, mean, maximum, standard deviation, and percentiles) and return "
            "up to 32 ranked authoritative secular-thermal SCVT cells for one physical field on the latest confirmed "
            "snapshot. Supports optional value bounds, vertical convection flow filtering, and limit=0 for "
            "statistics-only queries.",
            {{"field",
              {{"type", "string"},
               {"enum", std::move(fieldNames)},
               {"description", "Authoritative secular cell scalar field in SI units."}}},
             {"order",
              {{"type", "string"},
               {"enum", {"descending", "ascending"}},
               {"default", "descending"},
               {"description", "Sort direction for returned cells (ties break by ascending cellIndex)."}}},
             {"limit",
              {{"type", "integer"},
               {"minimum", 0},
               {"maximum", maximumPlanetCellQueryLimit},
               {"default", defaultPlanetCellQueryLimit},
               {"description", "Maximum ranked cells to return (0 for statistics only)."}}},
             {"minimumValue",
              {{"type", "number"}, {"description", "Optional inclusive lower bound filter on field value."}}},
             {"maximumValue",
              {{"type", "number"}, {"description", "Optional inclusive upper bound filter on field value."}}},
             {"verticalFlow",
              {{"type", "string"},
               {"enum", {"any", "upwelling", "downwelling"}},
               {"default", "any"},
               {"description", "Optional filter on mantle vertical flow sign."}}}},
            {"field"}));
    }
    return {{"tools", std::move(definitions)}};
}

} // namespace derivean::application
