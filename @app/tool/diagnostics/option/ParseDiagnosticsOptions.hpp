#pragma once

#include "diagnostics/option/DiagnosticsOptions.hpp"

#include <optional>

namespace derivean::application::tool {

std::optional<DiagnosticsOptions> parseDiagnosticsOptions(int argumentCount, char** argumentValues);

} // namespace derivean::application::tool
