#pragma once

#include "resource/schema/EmbeddedResourceView.hpp"

#include <string_view>

namespace derivean::sandbox {

[[nodiscard]] render::EmbeddedResourceView findEmbeddedSandboxResource(std::string_view resourcePath) noexcept;

} // namespace derivean::sandbox
