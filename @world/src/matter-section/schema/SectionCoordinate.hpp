#pragma once

namespace derivean::world {
struct SectionCoordinate {
    double horizontal;
    double vertical;
    bool operator==(const SectionCoordinate&) const = default;
};
} // namespace derivean::world
