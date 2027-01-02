#pragma once

#include "mcp/schema/SandboxMcpTools.hpp"
#include "scene/schema/SandboxSceneDescriptor.hpp"

#include <nlohmann/json_fwd.hpp>

namespace derivean::sandbox {

[[nodiscard]] nlohmann::json describeSandboxSceneDescriptor(const SandboxSceneDescriptor& descriptor);
[[nodiscard]] nlohmann::json describeSandboxSceneList(const SandboxWorldController& world);
[[nodiscard]] nlohmann::json describeSandboxChecklist(const SandboxWorldController& world);
[[nodiscard]] nlohmann::json describeSandboxState(const SandboxMcpTools& tools);

} // namespace derivean::sandbox
