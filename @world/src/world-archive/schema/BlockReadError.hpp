#pragma once

#include <stdexcept>

namespace derivean::world {
struct BlockReadError : std::runtime_error {
    using std::runtime_error::runtime_error;
};
} // namespace derivean::world
