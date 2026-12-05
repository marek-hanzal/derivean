#pragma once

#include "geometry/type/Vec3.hpp"
#include "grid/type/GridTags.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::tsunami {

struct TsunamiEvent {
    uint64_t id{};
    double startSeconds{};
    double magnitude{};
    int32_t cell{-1};

    [[nodiscard]] grid::CellId<grid::TectonicTag> cellId() const noexcept {
        return grid::CellId<grid::TectonicTag>{cell};
    }
};

struct TsunamiArrival {
    double seconds{};
    double distance{};
    int32_t upstream{-1};
};

struct TsunamiRoute {
    int32_t source{-1};
    std::vector<TsunamiArrival> arrival;

    [[nodiscard]] grid::CellId<grid::TectonicTag> sourceId() const noexcept {
        return grid::CellId<grid::TectonicTag>{source};
    }
};

struct TsunamiSource {
    uint64_t id{};
    std::size_t route{};
    double start{}, period{}, amplitude{}, depth{}, radius{};
};

// Routes are cached by source for the current bathymetry. The event list is derived
// from the calendar, so jump and continuous playback have the same wave state.
struct TsunamiState {
    std::vector<TsunamiSource> sources;
    std::vector<TsunamiRoute> routes;
    double nextCatalogueCheck{};
    bool initialized{};
};

struct TsunamiSignal {
    double age{};            // s after first arrival at this reference point
    double period{};         // s, duration of the single signed pulse
    double amplitude{};      // m, attenuation applied at reference depth
    double depth{};          // m, depth at which amplitude is defined
    geometry::Vec3 slowness; // ECEF tangent vector (s/m), points in travel direction
};

struct TsunamiSample {
    double height{};         // m above still water, signed
    geometry::Vec3 velocity; // m/s, depth-averaged horizontal velocity on the sphere
};

struct TsunamiPropagation {
    bool reachable{};
    double travelSeconds{};  // s, authoritative wet-graph shortest-path travel time
    double pathDistanceM{};  // m, connected wet-graph propagation path length
};

} // namespace derivean::tsunami
