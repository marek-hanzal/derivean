#include "mcp/fn/ParseMcpArguments.hpp"
#include "mcp/fn/ListMcpTools.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <optional>

namespace derivean::application {
namespace {
using nlohmann::json;

std::optional<std::uint64_t> unsignedInteger(const json& value) {
    if (value.is_number_unsigned() && value <= 9007199254740991ULL) {
        return value.get<std::uint64_t>();
    }
    if (value.is_string()) {
        const auto& digits = value.get_ref<const std::string&>();
        if (digits.size() > 1 && digits.front() == '0') {
            return {};
        }
        std::uint64_t parsed{};
        const auto* end = digits.data() + digits.size();
        const auto result = std::from_chars(digits.data(), end, parsed);
        if (result.ec == std::errc{} && result.ptr == end) {
            return parsed;
        }
    }
    return {};
}

bool finiteNumber(const json& input) {
    return input.is_number() && std::isfinite(input.get<double>());
}

// Only the primitive shapes declared by the native tools are permitted. Normalize
// unsigned decimal strings before any game command can observe the arguments.
bool normalize(const json& property, json& value) {
    if (property.contains("oneOf")) {
        const auto parsed = unsignedInteger(value);
        if (!parsed) {
            return false;
        }
        value = *parsed;
        return true;
    }
    const auto& type = property.at("type");
    if (type == "array") {
        return value.is_array() && value.size() == property.at("minItems") && std::ranges::all_of(value, finiteNumber);
    }
    if (type == "number") {
        return finiteNumber(value);
    }
    if (type == "boolean") {
        return value.is_boolean();
    }
    if ((type == "integer" && value.is_number_unsigned()) || (type == "string" && value.is_string())) {
        const auto& allowed = property.at("enum");
        return std::ranges::find(allowed, value) != allowed.end();
    }
    return false;
}
} // namespace

std::expected<nlohmann::json, std::string> parseMcpArguments(const nlohmann::json& parameters) {
    const auto& tools = listMcpTools().at("tools");
    const auto definition = std::ranges::find_if(tools, [&](const json& tool) {
        return tool.at("name") == parameters.at("name");
    });
    if (definition == tools.end()) {
        return std::unexpected("Operation unavailable. Use tools/list for available operations.");
    }
    auto arguments = parameters.value("arguments", json::object());
    const auto& schema = definition->at("inputSchema");
    const auto& properties = schema.at("properties");
    for (auto& [key, value] : arguments.items()) {
        const auto property = properties.find(key);
        if (property == properties.end()) {
            return std::unexpected("Unexpected argument: " + key);
        }
        if (!normalize(*property, value)) {
            return std::unexpected("Invalid " + key + ". Check the type and range in tools/list.");
        }
    }
    if (schema.contains("required")) {
        for (const auto& property : schema.at("required")) {
            const auto& key = property.get_ref<const std::string&>();
            if (!arguments.contains(key)) {
                return std::unexpected("Missing argument: " + key);
            }
        }
    }
    if (arguments.contains("screen")) {
        if (arguments.contains("positionMeters")) {
            return std::unexpected("Choose either positionMeters or screen.");
        }
        for (const auto& coordinate : arguments.at("screen")) {
            if (coordinate < 0 || coordinate > 1) {
                return std::unexpected("Screen coordinates must be between 0 and 1.");
            }
        }
    }
    return arguments;
}
} // namespace derivean::application
