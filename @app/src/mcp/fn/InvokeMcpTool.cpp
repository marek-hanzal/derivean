#include "mcp/fn/InvokeMcpTool.hpp"

#include "mcp/fn/DescribePlanet.hpp"
#include "mcp/fn/DescribePlanetDiagnostics.hpp"
#include "mcp/fn/ListMcpTools.hpp"
#include "mcp/fn/ParseMcpArguments.hpp"
#include "mcp/fn/PlanetViewTools.hpp"
#include "mcp/fn/SurfaceMcpTools.hpp"
#include "mcp/schema/McpTools.hpp"
#include "planet/service/PlanetControl.hpp"

#include <algorithm>
#include <filesystem>
#include <nlohmann/json.hpp>

namespace derivean::application {
namespace {

using engine::planetRun::Phase;
using nlohmann::json;

json success(json structured) {
    return {{"content", json::array({{{"type", "text"}, {"text", structured.dump()}}})},
            {"structuredContent", std::move(structured)}};
}

json error(std::string_view message) {
    return {{"content", json::array({{{"type", "text"}, {"text", message}}})}, {"isError", true}};
}

std::optional<PlanetDiagnosticsCursor> previousDiagnosticsCursor(const json& arguments) {
    if (!arguments.contains("previous")) {
        return std::nullopt;
    }
    const auto& previous = arguments.at("previous");
    return PlanetDiagnosticsCursor{
        previous.at("runIdentity").get<std::uint64_t>(),
        previous.at("revision").get<std::uint64_t>(),
        previous.at("timeMode").get_ref<const std::string&>() == "deepTime" ? simulation::time::TimeMode::DeepTime
                                                                            : simulation::time::TimeMode::DayTime,
    };
}

PlanetControl::Result advance(PlanetControl& planet, const json& arguments) {
    const auto runIdentity = arguments.at("runIdentity").get<std::uint64_t>();
    const auto revision = arguments.at("revision").get<std::uint64_t>();
    if (arguments.contains("steps")) {
        return planet.advance(arguments.at("steps").get<std::uint64_t>(), runIdentity, revision);
    }
    const auto numerator = arguments.at("numerator").get<std::uint64_t>();
    const auto denominator = arguments.at("denominator").get<std::uint64_t>();
    if (!numerator || !denominator) {
        return std::unexpected("Day Time numerator and denominator must be positive.");
    }
    return planet.advanceDayTime(simulation::time::ExactSeconds{numerator, denominator}, runIdentity, revision);
}

PlanetControl::Result command(PlanetControl& planet, const std::string& name, const json& arguments) {
    if (name == "game_start_planet") {
        engine::planetRun::Configuration configuration{};
        configuration.seed = arguments.at("seed").get<std::uint64_t>();
        configuration.surfaceRefinements = arguments.at("surfaceRefinements").get<unsigned>();
        configuration.stepCount = arguments.at("stepCount").get<std::uint64_t>();
        configuration.targetStep = arguments.at("targetStep").get<std::uint64_t>();
        configuration.mixingAmplitude = arguments.value("mixingAmplitude", configuration.mixingAmplitude);
        if (configuration.mixingAmplitude == 0.0) {
            configuration.mixingAmplitude = 0.0;
        }
        return planet.start(configuration);
    }
    if (name == "game_run_to") {
        return planet.runTo(arguments.at("targetStep").get<std::uint64_t>());
    }
    if (name == "game_pause") {
        return planet.pause();
    }
    if (name == "game_resume") {
        return planet.resume();
    }
    if (name == "game_enter_day_time") {
        return planet.enterDayTime();
    }
    if (name == "game_return_to_deep_time") {
        return planet.returnToDeepTime();
    }
    if (name == "game_advance" || name == "game_advance_day_time") {
        return advance(planet, arguments);
    }
    if (name == "game_set_view") {
        return editPlanetView(planet, arguments, planet.read().snapshot);
    }
    if (name == "game_enter_surface") {
        return handleEnterSurfaceMcp(planet, arguments);
    }
    if (name == "game_leave_surface") {
        return planet.leaveLocalSurface();
    }
    if (name == "game_move_surface") {
        return handleMoveSurfaceMcp(planet, arguments);
    }
    return std::unexpected("Operation unavailable.");
}

} // namespace

nlohmann::json invokeMcpTool(const nlohmann::json& parameters, const McpTools& tools) {
    const auto& name = parameters.at("name").get_ref<const std::string&>();
    if (!name.starts_with("game_")) {
        return nullptr;
    }
    const auto& definitions = listMcpTools().at("tools");
    const auto definition = std::ranges::find_if(definitions, [&](const json& tool) {
        return tool.at("name") == name;
    });
    const bool missingPlanet = name != "game_get_state" && name != "game_get_planet_diagnostics" &&
                               name != "game_screenshot" && name != "game_start_planet" && name != "game_save_planet" &&
                               name != "game_load_planet" && tools.planet.read().phase == Phase::empty;
    if (definition == definitions.end()) {
        std::string message = "Unknown game tool. Use tools/list for available operations.";
        if (missingPlanet) {
            message += " This instance has no planet.";
        }
        return error(message);
    }
    if (missingPlanet) {
        return error("Operation unavailable. There is no planet. Use game_start_planet first.");
    }
    const auto arguments =
        parseMcpArguments(parameters.value("arguments", json::object()), definition->at("inputSchema"));
    if (!arguments) {
        return error(arguments.error());
    }
    if (name == "game_get_planet_diagnostics") {
        return success(describePlanetDiagnostics(tools.planet.read(), previousDiagnosticsCursor(*arguments)));
    }
    if (name == "game_screenshot") {
        auto data = tools.screenshot();
        if (data.is_null()) {
            return error("No complete image available. Check the graphics device or wait for the first frame.");
        }
        return success(std::move(data));
    }
    if (name == "game_query") {
        auto data = queryPlanet(tools.planet, *arguments);
        return data ? success(std::move(*data)) : error(data.error());
    }
    if (name == "game_inspect_surface_point") {
        auto data = handleInspectSurfacePointMcp(tools.planet, *arguments);
        return data ? success(std::move(*data)) : error(data.error());
    }
    if (name == "game_save_planet" || name == "game_load_planet") {
        PlanetStorageTarget target{};
        if (arguments->contains("slot")) {
            target.slotName = arguments->at("slot").get_ref<const std::string&>();
        }
        if (arguments->contains("path")) {
            target.archivePath = std::filesystem::path(arguments->at("path").get_ref<const std::string&>());
        }
        if (arguments->contains("checkpointStep")) {
            target.checkpointStep = arguments->at("checkpointStep").get<std::uint64_t>();
        }
        auto outcome = name == "game_save_planet" ? tools.planet.savePlanetArchive(target)
                                                  : tools.planet.loadPlanetArchive(target);
        if (!outcome) {
            return error(outcome.error());
        }
        json state = describePlanetState(tools);
        state["archive"] = json{
            {"archivePath", outcome->archivePath.string()},
            {"sessionPath", outcome->sessionPath.string()},
            {"planetIdentityHash", outcome->planetIdentityHexadecimal},
            {"checkpointStep", std::to_string(outcome->checkpointStep)},
            {"checkpointCount", std::to_string(outcome->checkpointCount)},
            {"totalArchiveSizeBytes", std::to_string(outcome->totalArchiveSizeBytes)},
            {"loadDurationMilliseconds", outcome->loadDurationMilliseconds},
            {"archiveMutated", outcome->archiveMutated},
        };
        return success(std::move(state));
    }
    if (name != "game_get_state") {
        auto result = command(tools.planet, name, *arguments);
        if (!result) {
            return error(result.error());
        }
    }
    return success(describePlanetState(tools));
}

} // namespace derivean::application
