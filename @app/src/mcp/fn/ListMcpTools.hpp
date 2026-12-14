#pragma once

#include <nlohmann/json.hpp>

namespace derivean::application {

[[nodiscard]] const nlohmann::json& listMcpTools();

} // namespace derivean::application
