#pragma once
#include <expected>
#include <nlohmann/json.hpp>
#include <string>

namespace derivean::application {
[[nodiscard]] std::expected<nlohmann::json, std::string> parseMcpArguments(nlohmann::json arguments,
                                                                           const nlohmann::json& schema);
} // namespace derivean::application
