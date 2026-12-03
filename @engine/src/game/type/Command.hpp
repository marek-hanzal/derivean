#pragma once

#include "geometry/type/Vec3.hpp"
#include "world/type/VoxelWorld.hpp"

#include <optional>

namespace derivean {

inline constexpr int MaxBrushRadius = 13;
inline constexpr int DefaultBrushRadius = 7;

struct Command {
    double elapsed{};
    float x{}, z{};
    bool jump{}, sprint{}, active{};
    Position direction{};
    int radius{DefaultBrushRadius};
    BrushShape shape{BrushShape::Sphere};
    bool dig{}, place{};
    bool fly{};                          // toggles flight on the frame it is set
    bool boost{};                        // a sprint on foot, long-distance speed in flight
    float ascend{};                      // -1…1, vertical thrust in flight
    std::optional<Position> teleport;        // where to put the player's feet in local ENU, m
    std::optional<geometry::Vec3> teleportSphere; // unit ECEF direction on S² for global globe teleport
    bool teleportAim{};                      // Shift+Click raycast teleport to aimed surface point
    double timeRate{1};                  // calendar seconds per second of play; 0 holds the calendar still
    double timeJump{};                   // calendar seconds to skip at once
    std::optional<double> calendarTarget; // exact forward calendar destination
};

inline constexpr double MaxTimeRate = 365.0 * 86400.0;   // a year of calendar time per second of play

// The planet a game is played on.
struct PlanetOptions {
    uint64_t seed{42};
    double age{4.6e9};                              // yr
    std::optional<std::array<double, 2>> spawn;     // x and z in m; a shore near the origin when absent
    std::optional<geometry::Vec3> landingSphere;         // explicit unit ECEF landing coordinate chosen on the orbital globe
    bool checkpointPublished{false};                // true when `checkpoint` already has finalized surface state at `age`
    unsigned threads{};                             // 0 sizes the pools from the machine
    int cubeReach{192};                             // cubes from the eye to the side of a level's box: a cube there is 1/reach rad wide
};

} // namespace derivean
