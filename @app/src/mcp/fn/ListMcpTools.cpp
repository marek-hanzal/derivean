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
            "If a live tick is in flight, time pauses and the request returns a retry error. "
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
            "preserving omitted inputs. Returns the resulting scene state.",
            {{"seed",
              {{"type", "string"}, {"pattern", "^[0-9]{1,20}$"}, {"description", "Unsigned 64-bit decimal seed."}}},
             {"cellCount", {{"type", "integer"}, {"enum", {2562, 10242}}}}}),
    });
    if (tools.setView) {
        definitions.push_back(buildToolDefinition(
            "game_set_view",
            "Set globe, flat map or surface. Map settings open the map unless projection is explicit. "
            "The solar-energy layer has no data when game_get_state reports null solarEnergyIntervalSeconds. "
            "magma-temperature and melt-fraction show the current magma potential temperature and melt fraction. "
            "convective-flux shows the peak outward radial eddy flux per column (W/m²). "
            "mantle-speed shows the peak 3D speed over depth in each column (m/s). "
            "magma-buoyancy shows top mantle radial buoyancy (m/s², positive outward). "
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
            "Inspect a confirmed Voronoi cell by index or coordinates, including area and shared edges. "
            "The cell and its neighbors report cell-mean solar irradiance (W/m²) and last-step energy (J/m²) "
            "before atmosphere or eclipses. Solar energy is null when solarEnergyIntervalSeconds is null. "
            "Current magma readings include elementMassesKilograms, silicate mass (kg), enthalpy (J), "
            "potential temperature (K), melt fraction (0 to 1) and peak 3D speed over depth (m/s). "
            "The selected cell includes atmosphereColumn and interiorLayers from the surface to the core boundary. "
            "Each layer reports dynamicPressurePascals separately from the reference pressure. Velocity (m/s) and "
            "momentum (kg·m/s) use planet-fixed Cartesian axes (x, y, z). Positive radialVelocityMetersPerSecond and "
            "innerFaceOutwardKilogramsPerSecond point toward the surface. lateralToNeighborKilogramsPerSecond "
            "follows neighbors array order, positive toward each neighbor. "
            "See game_get_state.liquidCore for the shared core. The model has no cooling "
            "or surface temperature.",
            {{"cellIndex",
              {{"type", "integer"},
               {"minimum", 0},
               {"maximum", std::numeric_limits<std::uint32_t>::max()},
               {"description", "Zero-based authoritative Voronoi cell index (exclusive with coordinates)."}}},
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
            "up to 32 ranked authoritative Voronoi cells for one cell field on the latest confirmed "
            "snapshot. Supports optional value bounds and limit=0 for statistics only. Solar energy queries fail "
            "when game_get_state reports null solarEnergyIntervalSeconds. Ranked cells include current magma "
            "elementMassesKilograms. Use game_get_state.magmaOcean for mass and enthalpy totals.",
            {
                {"field",
                 {{"type", "string"},
                  {"enum", std::move(fieldNames)},
                  {"description", "Cell geometry, instantaneous solar irradiance (W/m²), last-step solar energy "
                                  "(J/m²) or current magma properties. Solar fields are cell means before atmosphere "
                                  "or eclipses. Magma fields give each cell's silicate mass (kg), enthalpy (J), "
                                  "potential temperature (K), melt fraction (0 to 1), peak radial eddy flux (W/m²), "
                                  "peak 3D speed over depth (m/s) and "
                                  "upperLayerBuoyancyMetersPerSecondSquared (m/s², positive outward)."}}},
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
            },
            {"field"}));
    }
    return {{"tools", std::move(definitions)}};
}

} // namespace derivean::application
