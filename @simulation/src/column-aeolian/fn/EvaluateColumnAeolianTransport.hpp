#pragma once

#include "column-aeolian/schema/ColumnAeolianTransportSnapshot.hpp"
#include "column-hydrosphere/schema/ColumnHydrologicDrainageSnapshot.hpp"
#include "column-hydrosphere/schema/PlanetarySurfaceWindField.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnAeolian {

// Evaluates deterministic per-column local friction velocity, Fecan (1999) moisture-inhibited saltation threshold,
// Kok et al. (2012) Rayleigh-gust saltation mass flux, Andreotti et al. (2002) aerodynamic drag length, and continuous
// sand-accumulation / deflation-lag potentials without mutating PlanetColumns (1T == NT bitwise identical).
[[nodiscard]] ColumnAeolianTransportSnapshot evaluateColumnAeolianTransport(
    const planetColumns::PlanetColumns& columns, const columnHydrosphere::PlanetarySurfaceWindField& windField,
    const columnHydrosphere::ColumnHydrologicDrainageSnapshot& drainageSnapshot,
    double elapsedSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds),
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnAeolian
