#pragma once

#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {

struct AuthoritativeCrustalReliefData;

// Populates read-only tectonic, surface wind, hydrologic drainage, cryosphere, and aeolian transport process fields,
// computes planetary environmental lapse rate, and updates per-cell geological matte albedos and optical properties.
void populateSurfaceProcessReliefFields(
    const planetRun::Snapshot& snapshot, bool anySurfaceWater,
    const simulation::columnClimate::TwoDimensionalSurfaceWindField& sharedSurfaceWindField, core::WorkQueue* workQueue,
    AuthoritativeCrustalReliefData& dataInOut);

} // namespace derivean::engine::surfaceExplorer
