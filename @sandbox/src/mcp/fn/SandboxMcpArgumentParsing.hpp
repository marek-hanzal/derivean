#pragma once

#include "mcp/schema/SandboxMcpTools.hpp"

#include <cmath>
#include <nlohmann/json.hpp>
#include <optional>
#include <set>
#include <string>
#include <string_view>

namespace derivean::sandbox::detail {

[[nodiscard]] inline nlohmann::json makeSandboxToolSuccess(nlohmann::json structuredContent) {
    return {
        {"content", nlohmann::json::array({{{"type", "text"}, {"text", structuredContent.dump()}}})},
        {"structuredContent", std::move(structuredContent)},
    };
}

[[nodiscard]] inline nlohmann::json makeSandboxToolError(std::string_view errorMessage) {
    return {
        {"content", nlohmann::json::array({{{"type", "text"}, {"text", errorMessage}}})},
        {"isError", true},
    };
}

[[nodiscard]] inline bool validateSandboxAllowedKeys(const nlohmann::json& arguments,
                                                     const std::set<std::string_view>& allowedKeys,
                                                     std::string& errorMessageOut) {
    if (!arguments.is_object()) {
        errorMessageOut = "Tool arguments must be a JSON object.";
        return false;
    }
    for (const auto& [key, _] : arguments.items()) {
        if (!allowedKeys.contains(key)) {
            errorMessageOut = "Unexpected argument key: " + key;
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline std::optional<double> readSandboxFiniteNumber(const nlohmann::json& arguments, const char* key,
                                                                   std::string& errorMessageOut) {
    if (!arguments.contains(key)) {
        return std::nullopt;
    }
    const auto& value = arguments.at(key);
    if (!value.is_number()) {
        errorMessageOut = std::string("Argument '") + key + "' must be a number.";
        return std::nullopt;
    }
    const double number = value.get<double>();
    if (!std::isfinite(number)) {
        errorMessageOut = std::string("Argument '") + key + "' must be finite.";
        return std::nullopt;
    }
    return number;
}

[[nodiscard]] inline std::optional<bool> readSandboxBoolean(const nlohmann::json& arguments, const char* key,
                                                            std::string& errorMessageOut) {
    if (!arguments.contains(key)) {
        return std::nullopt;
    }
    const auto& value = arguments.at(key);
    if (!value.is_boolean()) {
        errorMessageOut = std::string("Argument '") + key + "' must be a boolean.";
        return std::nullopt;
    }
    return value.get<bool>();
}

[[nodiscard]] nlohmann::json handleSandboxMoveSurfaceMcp(const nlohmann::json& arguments, const SandboxMcpTools& tools);
[[nodiscard]] nlohmann::json handleSandboxSelectChecklistItemMcp(const nlohmann::json& arguments,
                                                                 const SandboxMcpTools& tools);
[[nodiscard]] nlohmann::json handleSandboxSetChecklistStatusMcp(const nlohmann::json& arguments,
                                                                const SandboxMcpTools& tools);

} // namespace derivean::sandbox::detail
