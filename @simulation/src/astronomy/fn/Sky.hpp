#pragma once

#include "astronomy/type/Instant.hpp"
#include "astronomy/type/Sky.hpp"

namespace derivean::astronomy {

Sky skyAt(const Instant& instant);

} // namespace derivean::astronomy
