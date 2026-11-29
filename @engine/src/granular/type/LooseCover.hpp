#pragma once

#include "voxel/constant/Materials.hpp"
#include "voxel/type/Grid.hpp"

#include <cstdint>

namespace derivean {

struct Game;

// Budgeted state for active 1/16 light granular surface cover (snow, sand, silt, ash, gravel)
// displaced by player movement and aeolian wind (Bagnold 1941).
struct LooseCoverState {
    double windAccumulator{};
    double stepDistance{};
    uint64_t windCursor{};
};

// True for dry light loose materials that displace in 1/16 height steps under footsteps and wind.
bool isLooseCoverMaterial(Material material);

// Displaces 1/16 layers under the player's feet when walking, sprinting, or landing on snow,
// sand, silt, ash, or gravel — leaving real depressions and kicking airborne 1/16 grains into wind.
void disturbLooseCoverByPlayer(Game& game, Position feet, Position velocity, Position wind,
                               bool onGround, bool landedHard, double dt);

// Entrains 1/16 windward dust/snow/sand/ash grains when wind exceeds threshold speed and relaxes
// overly steep 1/16 loose-cover steps downslope (water remains untouched).
void stepWindLooseCover(Game& game, Position feet, Position wind, double dt);

} // namespace derivean
