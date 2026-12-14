#pragma once
#include <expected>
#include <nlohmann/json.hpp>
#include <string>

namespace derivean::application {
[[nodiscard]] std::expected<nlohmann::json, std::string> parseMcpArguments(const nlohmann::json& parameters);
} // namespace derivean::application
