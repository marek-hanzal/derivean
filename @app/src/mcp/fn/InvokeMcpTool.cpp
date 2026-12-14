#include "mcp/fn/InvokeMcpTool.hpp"
#include "mcp/fn/DescribePlanet.hpp"
#include "mcp/fn/ParseMcpArguments.hpp"
#include "mcp/fn/PlanetViewTools.hpp"

namespace derivean::application {
namespace {
using engine::planetRun::Phase;
using nlohmann::json;

json error(const std::string& message) {
    return {{"content", json::array({{{"type", "text"}, {"text", message}}})}, {"isError", true}};
}

json success(json data) {
    return {{"content", json::array({{{"type", "text"}, {"text", data.dump()}}})},
            {"structuredContent", std::move(data)}};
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
        return planet.start(
            {arguments.at("seed").get<std::uint64_t>(), arguments.at("surfaceRefinements").get<unsigned>(),
             arguments.at("stepCount").get<std::uint64_t>(), arguments.at("targetStep").get<std::uint64_t>()});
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
    if (name == "game_advance" || name == "game_advance_day_time") {
        return advance(planet, arguments);
    }
    if (name == "game_set_view") {
        return editPlanetView(planet, arguments);
    }
    return std::unexpected("Operation unavailable.");
}
} // namespace

nlohmann::json invokeMcpTool(const nlohmann::json& parameters, const McpTools& tools) {
    const auto& name = parameters.at("name").get_ref<const std::string&>();
    if (!name.starts_with("game_")) {
        return nullptr;
    }
    const auto arguments = parseMcpArguments(parameters);
    if (!arguments) {
        if (name != "game_get_state" && name != "game_screenshot" && name != "game_start_planet" &&
            tools.planet.read().phase == Phase::empty) {
            return error("Operation unavailable. There is no planet. Use game_start_planet first.");
        }
        return error(arguments.error());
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
    if (name != "game_get_state") {
        if (auto result = command(tools.planet, name, *arguments); !result) {
            return error(result.error());
        }
    }
    return success(describePlanetState(tools));
}
} // namespace derivean::application
