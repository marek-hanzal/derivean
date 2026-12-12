#pragma once

#include "world-volume/schema/VolumeAddress.hpp"

#include <map>

namespace derivean::world {

enum class Division { Horizontal, Depth };

// Only split nodes occupy storage. Every other volume is implicit.
using VolumePartition = std::map<VolumeAddress, Division>;

} // namespace derivean::world
