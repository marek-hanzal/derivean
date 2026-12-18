#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "matter/schema/MatterSnapshot.hpp"
#include "sample-time/schema/SampleTime.hpp"

#include <memory>

namespace derivean::engine::planetRun {

struct ProductionContinuation {
    std::shared_ptr<const simulation::crustalTectonics::PlanetaryMorphologyMemory> morphologyMemory;
    std::shared_ptr<const simulation::crustalSurface::CrustalSurfaceState> crustalSurface;
};

struct PlanetSample {
    world::MatterView matter;
    simulation::time::SampleTime time;
    ProductionContinuation continuation;
};

} // namespace derivean::engine::planetRun
