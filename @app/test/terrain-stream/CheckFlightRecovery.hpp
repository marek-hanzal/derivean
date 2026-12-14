#pragma once
#include "planet/service/LocalTerrainControl.hpp"

namespace derivean::application::test {
void checkFlightRecovery(const LocalTerrainControl::Snapshot& first, const LocalTerrainControl::Snapshot& second,
                         const LocalTerrainControl::Snapshot& third);
} // namespace derivean::application::test
