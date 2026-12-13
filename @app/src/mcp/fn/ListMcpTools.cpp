#include "mcp/fn/ListMcpTools.hpp"
#include "mcp/fn/MaterialActionProperties.hpp"

#include "planet-cell-mcp/constant/PlanetCellMcpLimits.hpp"
#include "planet-cell-mcp/constant/PlanetCellQueryFieldDescriptors.hpp"
#include "planet-event-mcp/constant/PlanetEventMcpLimits.hpp"
#include "world-grid/constant/Resolution.hpp"
#include "world-volume/fn/Volume.hpp"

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
            "keeping the current seed when omitted. Returns the resulting scene state.",
            {{"seed",
              {{"type", "string"}, {"pattern", "^[0-9]{1,20}$"}, {"description", "Unsigned 64-bit decimal seed."}}}}),
    });
    if (tools.saveCheckpoint) {
        definitions.push_back(
            buildToolDefinition("game_save_checkpoint",
                                "Save the paused confirmed planet to the launch-time --save-checkpoint path. "
                                "Poll game_get_state until checkpoint.writing is false and check checkpoint.error.",
                                {{"worldRunIdentifier", {{"type", "integer"}, {"minimum", 1}}},
                                 {"snapshotRevision", {{"type", "integer"}, {"minimum", 1}}}},
                                {"worldRunIdentifier", "snapshotRevision"}));
    }
    if (tools.materialAction) {
        definitions.push_back(buildToolDefinition(
            "game_transfer_material",
            "Exchange two 0.125 m voxels in one manual tick while paused. Use the confirmed run and revision. "
            "Angles are intrinsic yaw, pitch and roll at each cell centre. The second site's calculation is refined. "
            "Poll game_get_state until ready or failed. Rejection preserves the confirmed snapshot.",
            materialActionProperties(tools, false),
            {"worldRunIdentifier", "snapshotRevision", "durationSeconds", "transfer"}));
        definitions.push_back(buildToolDefinition(
            "game_coarsen_volume",
            "Merge the selected leaf and its direct siblings in one paused tick. Requires all siblings to be leaves. "
            "Use the confirmed run and revision. Poll game_get_state until ready or failed.",
            materialActionProperties(tools, true),
            {"worldRunIdentifier", "snapshotRevision", "durationSeconds", "volume"}));
    }
    if (tools.setView) {
        definitions.push_back(buildToolDefinition(
            "game_set_view",
            "Set globe, flat map or surface. Map settings open the map unless projection is explicit. "
            "The solar-energy layer has no data when game_get_state reports null solarEnergyIntervalSeconds. "
            "free-surface shows surfaceDisplacementMeters relative to the reference sphere, positive outward. "
            "magma-temperature and melt-fraction show mass-weighted column means. "
            "surface-contact-temperature (K) and silicate-vapor (kg/m²) show the year-zero contact. "
            "specific-internal-energy samples local silicate internal energy (J/kg). "
            "cell-volume samples the world grid at depthMeters along each surface cell center ray (km³). "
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
            "Inspect a surface cell and four neighbors. Volume geometry, faces and adjacent cells appear under "
            "volume at the selected depth. Coordinates sample the exact ray. An index samples the cell center "
            "as on the map. volume.voxel reports cube geometry, leaf intersections and exterior in cubic meters. "
            "Its shares identify volume fractions and material owners. For each located share, frame gives the "
            "local probe, owner axes, reconstructed volume fraction and point agreement. "
            "Contacts reference shares and connected "
            "components by zero-based index. Each area in m² is clipped to the voxel with the vector pointing "
            "out of the first share. The centerMaterial field samples a point. "
            "volume.materialProfile reports local portions, kg, J, J/kg, pressure and its anomaly from the shell "
            "(Pa), bulk density (kg/m³) and speed (m/s). Each supported silicate portion has "
            "meltFraction by mass and silicateProfile with meltVolumeFraction, density, "
            "effectiveViscosityPascalSeconds "
            "and limits of the dry model. specificInternalEnergyJoulesPerKilogram samples "
            "the centre. ownerSpecificInternalEnergyJoulesPerKilogram covers all stock in ownerAddress. "
            "advectedMassFraction divides face arrivals and a replacement host of foreign origin by total mass "
            "including inserts. A refined query returns the containing volume's stock and ownerAddress. "
            "An unavailable profile is distinct from empty "
            "space. accounting gives storage quanta and pendingRemainders outside stock. exactBalance v2 encodes "
            "mass, internal energy and three momentum counts in that order as signed 128-bit big-endian hex words. "
            "Gas inventory is column-integrated. atmosphereColumn separates vaporElementMassesKilograms from "
            "gasMoles. Positive massFromRockKilograms means outgassing. energyFromRockJoules records silicate "
            "potential enthalpy lost including the dissolved-species correction. "
            "Solar irradiance (W/m²) and last-step energy (J/m²) precede atmosphere and eclipses. "
            "Solar energy is null when solarEnergyIntervalSeconds is null. "
            "The column includes atmosphereColumn and interiorLayers. materialTransfers reports confirmed exchanges. "
            "See game_get_state.liquidCore for the shared core.",
            {{"depthMeters",
              {{"type", "number"},
               {"description", "Defaults to map depth. Negative above the surface, positive toward the center."}}},
             {"historyPortionIdentifier",
              {{"type", "string"},
               {"pattern", "^[0-9]{1,20}$"},
               {"description", "Filter volume.transferHistory by portion and descendants instead of probe centre."}}},
             {"voxelEdgeMeters",
              {{"type", "number"},
               {"exclusiveMinimum", 0},
               {"description",
                "Edge in meters, default 0.125. The diagonal must be shorter than the central half-width."}}},
             {"voxelYawDegrees",
              {{"type", "number"}, {"description", "Intrinsic rotation around local up in yaw, pitch, roll order."}}},
             {"voxelPitchDegrees",
              {{"type", "number"},
               {"description", "Intrinsic rotation around local north in yaw, pitch, roll order."}}},
             {"voxelRollDegrees",
              {{"type", "number"}, {"description", "Intrinsic rotation around local east in yaw, pitch, roll order."}}},
             {"horizontalRefinements", {{"type", "integer"}, {"minimum", 0}, {"maximum", world::maximumRefinements}}},
             {"depthRefinements", {{"type", "integer"}, {"minimum", 0}, {"maximum", world::maximumRefinements}}},
             {"cellIndex",
              {{"type", "integer"},
               {"minimum", 0},
               {"maximum", std::numeric_limits<std::uint32_t>::max()},
               {"description", "Zero-based surface cell index (exclusive with coordinates)."}}},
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
            "up to 32 ranked surface cells for one cell field on the latest confirmed "
            "snapshot. Supports optional value bounds and limit=0 for statistics only. Solar energy queries fail "
            "when game_get_state reports null solarEnergyIntervalSeconds. Ranked cells include current magma "
            "elementMassesKilograms. Use game_get_state.magmaOcean for mass and internal energy totals. "
            "Specific internal energy, pressure, pressure anomaly, density, speed and advectedMassFraction (0 to 1) "
            "use depthMeters from game_set_view. Cells without readings at that depth are excluded.",
            {
                {"field",
                 {{"type", "string"},
                  {"enum", std::move(fieldNames)},
                  {"description", "Cell geometry, instantaneous solar irradiance (W/m²), last-step solar energy "
                                  "(J/m²), contactTemperatureKelvin, silicateVaporKilogramsPerSquareMeter or "
                                  "current magma properties. Solar fields are cell means before atmosphere "
                                  "or eclipses. Magma fields give each cell's silicate mass (kg), internal energy (J), "
                                  "potential temperature (K), melt fraction (0 to 1) and "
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
