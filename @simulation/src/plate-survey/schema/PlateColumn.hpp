#pragma once

#include <array>
#include <cstdint>
#include <optional>

namespace derivean::simulation::planet {

struct PlateColumn {
    // Minimum surface index of a coherent patch at this instant. Never a material identifier.
    std::optional<std::uint32_t> region;
    double connectedFraction{};
    double fracturedThicknessFraction{};
    double stressPascals{}; // Invariant of the in-plane response including vertical shortening.
    std::array<std::uint32_t, 4> interfaces{};

    bool operator==(const PlateColumn&) const = default;
};

} // namespace derivean::simulation::planet
