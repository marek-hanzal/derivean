#pragma once

#include "resource/type/ApplicationResourceView.hpp"

#include <string_view>

namespace derivean::application {

ApplicationResourceView findApplicationResource(std::string_view resourcePath) noexcept;

} // namespace derivean::application
