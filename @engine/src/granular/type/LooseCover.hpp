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
    double moistureAccumulator{};
    double stepDistance{};
    uint64_t windCursor{};
};

// True for deformable loose/soft materials that respond in 1/16 height steps under 80 kg load & wind.
bool isLooseCoverMaterial(Material material);

// Physical 80 kg player weight & impact interaction with 1/16 loose/soft/wet/molten cover:
// standing sinkage, stride footprints with lateral rim displacement, landing craters & kicked grains.
void disturbLooseCoverByPlayer(Game& game, Position feet, Position velocity, Position wind,
                               bool onGround, bool landedHard, double landingSpeed, double gravityMs2,
                               double dt, double airTempC = 15.0);

// Falling Jolt debris boulder impact indentation & radial 1/16 displacement on loose/molten ground.
void disturbCoverByDebris(Game& game, Position impactCenter, double massKg, double speedMs, double airTempC = 15.0);

// Entrains 1/16 windward dust/snow/sand/ash grains when wind exceeds threshold speed and relaxes
// overly steep 1/16 loose-cover steps downslope (moisture-coupled capillary cohesion vs mud liquefaction).
void stepWindLooseCover(Game& game, Position feet, Position wind, double dt, double airTempC = 15.0);

// Advances budgeted 1/16 pore moisture (rain, water contact, capillary wicking, solar/wind evaporation)
// and snow-in-mixture thawing (Snow + Soil -> wet mud; Warren & Wiscombe 1980).
void stepCoverMoistureAndPhase(Game& game, Position feet, double airTempC, Position wind, double sunElev, double dt);

} // namespace derivean
