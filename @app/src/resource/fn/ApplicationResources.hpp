#pragma once

#include "resource/schema/ApplicationResourceView.hpp"

#include <string_view>

namespace derivean::application {

ApplicationResourceView findApplicationResource(std::string_view resourcePath) noexcept;

} // namespace derivean::application
