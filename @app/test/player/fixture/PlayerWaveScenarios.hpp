#pragma once

#include "player/fixture/PlayerWaveFixture.hpp"

namespace derivean::application::test::player_contract::waves {

bool verifyMoltenWaveFooting(const PlayerWaveFixture& fixture);
bool verifyFlyingWaveCrest(const PlayerWaveFixture& fixture);
bool verifyNarrowWaveSweep(const PlayerWaveFixture& fixture);

} // namespace derivean::application::test::player_contract::waves

namespace derivean::application::test::player_contract::buoyancy {

bool verifyMaterialBuoyancy(const PlayerWaveFixture& fixture);
bool verifyAccidentalSubmergence(const PlayerWaveFixture& fixture);

} // namespace derivean::application::test::player_contract::buoyancy

namespace derivean::application::test::player_contract::support {

bool verifyRisingSolidSupport(const PlayerWaveFixture& fixture);

} // namespace derivean::application::test::player_contract::support

namespace derivean::application::test::player_contract::submergence {

bool verifySubmergedFluidUnderside(const PlayerWaveFixture& fixture);
bool verifyNearPlaneLiquidCoverage(const PlayerWaveFixture& fixture);

} // namespace derivean::application::test::player_contract::submergence
