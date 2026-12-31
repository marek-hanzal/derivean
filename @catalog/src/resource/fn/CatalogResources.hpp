#pragma once

#include "resource/schema/EmbeddedResourceView.hpp"

#include <string_view>

namespace derivean::catalog {

[[nodiscard]] render::EmbeddedResourceView findEmbeddedCatalogResource(std::string_view resourcePath) noexcept;

} // namespace derivean::catalog
