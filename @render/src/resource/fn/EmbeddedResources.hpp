#pragma once

#include "resource/schema/EmbeddedResourceView.hpp"

#include <string_view>

namespace derivean::render {

EmbeddedResourceView findEmbeddedRenderResource(std::string_view resourcePath) noexcept;

} // namespace derivean::render
