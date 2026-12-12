#pragma once

#include <compare>
#include <cstdint>
#include <string>

namespace derivean::world {

struct MaterialIdentity {
    std::string name;
    std::uint32_t version{};
    auto operator<=>(const MaterialIdentity&) const = default;
};

} // namespace derivean::world
