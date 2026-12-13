// 285 lines keep the single native tools/list response and its conditional tool schemas together.
#include "mcp/fn/ListMcpTools.hpp"

#include "planet-cell-mcp/constant/PlanetCellMcpLimits.hpp"
#include "planet-cell-mcp/constant/PlanetCellQueryFieldDescriptors.hpp"
#include "planet-event-mcp/constant/PlanetEventMcpLimits.hpp"
#include "planet-view-mcp/fn/PlanetViewMcp.hpp"
#include "surface-control-mcp/fn/ControlPlayerMcp.hpp"
#include "surface-visit-mcp/fn/VisitSurfaceMcp.hpp"
#include "world-grid/constant/Resolution.hpp"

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
                "ends after a step. probedCell.surfaceHeightMeters is signed outward from the reference sphere. "
                "probedCell.shellThicknessMeters describes the full column. probedCell.silicateStrength reports "
                "local strength at the map depth. supportDurationSeconds is the held load duration. "
                "probedCell.relief, faults, plates, magma and lava match the fields under "
                "game_get_planet_cell.volume. ") +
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
    if (tools.visitSurface) {
        definitions.push_back(buildToolDefinition(
            "game_visit_surface",
            "In --generation-inspector with terrain or after generation, move the player to an exact "
            "geographic point on the occupied voxel ground and enter 3D without advancing time. "
            "Pause and wait for ready and player.stopped. Use the identifiers from game_get_state. "
            "Returns the resulting state. Loading a checkpoint starts the player at the default spawn.",
            surfaceVisitProperties(),
            {"worldRunIdentifier", "snapshotRevision", "latitudeDegrees", "longitudeDegrees", "yawDegrees",
             "pitchDegrees"}));
    }
    if (tools.controlPlayer) {
        definitions.push_back(buildToolDefinition(
            "game_control_player",
            "On the paused live surface use the identifiers from game_get_state. Optional camera angles and flight "
            "mode persist. Axes default to zero and release automatically. Send just the identifiers to clear input. "
            "Positive seconds admit one planet tick with normal player collisions. See player.walkMetersPerSecond "
            "and player.flightMetersPerSecond. Forward and lateral share a unit limit. Obstacles can shorten travel. "
            "Poll game_get_state while player.controlPending. Check ready, player.stopped and no player.failed. "
            "The game stays paused. Resume with game_set_running after completion.",
            playerControlProperties(), {"worldRunIdentifier", "snapshotRevision"}));
    }
    if (tools.setView) {
        definitions.push_back(buildToolDefinition(
            "game_set_view",
            "Set globe, flat map or surface. Map settings open the map unless projection is explicit. "
            "The solar-energy layer has no data when game_get_state reports null solarEnergyIntervalSeconds. "
            "surface-height shows signed rock surface height (m) from the reference sphere, independent of depth. "
            "Blue is below, red above. Zero at initialization. "
            "relief shows dry surface height (fill) and basal displacement (dots) on separate signed scales, "
            "purple below to amber above. Arrows show accepted horizontal surface motion when available. "
            "cell-volume samples the world grid at depthMeters along each surface cell center ray (km³). "
            "cell-area shows each surface cell in km². At depthMeters, material identifies the stock, "
            "density shows mass per owner volume (kg/m³) and specific-internal-energy shows energy per mass (J/kg). "
            "energy-deviation shows the signed difference from the material's reference specific energy (J/kg). "
            "temperature (K, slice scale) and melt-fraction (mass percent on screen) sample dry silicate portions "
            "at local pressure. shear-strength shows retained shear strength at depthMeters (MPa on screen). "
            "Gray indicates no applicable silicate reading. shell-thickness shows equivalent supporting thickness "
            "from the rock surface (km on screen), independent of depthMeters. Both use a 100 kyr mechanical load "
            "at fixed strain and linear scales spanning the current readings. "
            "faults draws finite surface traces. Cyan means open, amber records slip, pink indicates both, "
            "gray a closed trace without slip. Width scales to the current maximum of opening and accumulated slip. "
            "The HUD lists every trace crossing the probed column and whether depthMeters intersects its section. "
            "magma tracks melt paths in the last thermal interval independently of depthMeters. Orange to gold "
            "means surface delivery, purple an intrusion, dark no transfer. The HUD selects the greatest mass "
            "delivered, then greatest mass extracted, then lowest marker index. "
            "lava shows cumulative solidified mass (kg) per cell at the current material marker positions, "
            "independent of depthMeters. Dark means none. Violet to gold uses a cube root scale up to the peak "
            "cell mass. A ring marks the largest pulse in each cell last interval, lowest marker index on ties. "
            "Pulses have already cooled. "
            "plates shows accepted surface motion after a thermal interval. Gray means no assigned region. The probe "
            "compares depthMeters and both sides of each edge (second minus first, + opening, + slip along up cross "
            "normal). mantle-flow and mixing-heat require a thermal interval (even partial) and a cut through silicate "
            "(e.g. 750 m). Both use signed logarithmic slice scales. mantle-flow maps calculated radial velocity "
            "at interval start (m/s, positive up). Gray is empty. mixing-heat maps the actual "
            "net heat received by the volume from unresolved mixing over that interval (J, positive gain). "
            "gravity shows radial acceleration magnitude (m/s²) and pressure shows hydrostatic pressure (Pa). "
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
            "Read events recorded for the confirmed snapshot, optionally filtered by kind and displacement. "
            "The current material model has no event source and returns an empty list.",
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
            "volume.surfaceHeightMeters is the signed rock surface height above the reference sphere at that cell. "
            "volume.relief gives surface and base offsets from R and 63R/64 (+ up), upper thickness, densities and "
            "pressure anomaly at the compensation radius. Its optional change reports net mass gains (positive in) "
            "and both layer contributions to height change. magmaMassGainCounts is included positively "
            "in the surface gain and negatively in the basal gain. "
            "volume.materialProfile reports owner portions, densityKilogramsPerCubicMeter and point "
            "specificInternalEnergyJoulesPerKilogram. For known materials, specificEnergyDeviationJoulesPerKilogram "
            "is the signed difference from that material's initial mean (J/kg). "
            "Density is zero in empty space and unknown when unavailable. Neither has specific energy or deviation. "
            "For a valid local dry silicate sample, volume.materialProfile.silicate reports temperatureKelvin, "
            "meltMassFraction (0 to 1), solidusKelvin and liquidusKelvin at the sample pressure. "
            "volume.silicateStrength.retainedShearStrengthPascals is the local shear limit retained after a "
            "fixed strain for volume.supportDurationSeconds (100 kyr). volume.shellThicknessMeters is the "
            "equivalent supporting thickness over that duration at all depths. Unavailable readings are omitted. "
            "For unrefined silicate after even a partial thermal interval, volume.mantleFlow gives start, "
            "durationSeconds, calculated velocity (radialMetersPerSecond, speedMetersPerSecond), outward volume "
            "rates by face, buoyancy and viscous resistance at interval start, and actual mixingHeatGainJoules. "
            "resolvedTransportApplied indicates resolved transport. outwardMassKilograms gives the six actual "
            "transfers in the same face order, positive out of the volume. "
            "outwardSurfaceMassCounts (layer 3) and outwardBasalMassCounts (layer 2) report the lateral "
            "adjustments included in those transfers, in exact counts with massFractionBits. "
            "volume.magma.paths lists paths from the column during the last thermal interval. Each transfer "
            "is already included in the radial mass balance. opening gives byCell and planet at start. "
            "Current byCell and planet include an estimate from start if intervalClosed is false. "
            "The next observation replaces that estimate, so only closed gross totals are monotone. "
            "held is the remaining liquid at outlets and is part of the upper stock. Paths give the route "
            "after fault motion. outlets give the final coordinates after the radial mass change. "
            "volume.plates reports the current region, accepted surface and layer motion, four interfaces and "
            "material markers ending in this column. The layer is null outside silicate. "
            "volume.faults.traces includes closed sections. atDepth tests the cut against their vertical extent. "
            "insideOpening tests this point against the finite walls without changing occupancy. "
            "When a radial reference exists, volume.hydrostatics gives "
            "enclosedMassKilograms, gravityMetersPerSecondSquared (magnitude), pressurePascals and "
            "referenceDensityKilogramsPerCubicMeter. Gravity persists above the reference sphere. "
            "Solar irradiance (W/m²) and last-step energy (J/m²) precede eclipses. "
            "Solar energy is null when solarEnergyIntervalSeconds is null.",
            {{"depthMeters",
              {{"type", "number"},
               {"description", "Defaults to map depth. Negative above the reference sphere, positive inward."}}},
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
            "when game_get_state reports null solarEnergyIntervalSeconds.",
            {
                {"field",
                 {{"type", "string"},
                  {"enum", std::move(fieldNames)},
                  {"description",
                   "Reference area (m²), signed surface height (m), instantaneous solar irradiance (W/m²) or last-step "
                   "solar energy (J/m²). Solar fields are cell means before eclipses."}}},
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
