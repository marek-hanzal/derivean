#pragma once

#include "planet/fn/PlanetInternal.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "tectonics/fn/Tectonics.hpp"

#include <atomic>

namespace derivean::planet {

// Reusable double-buffered staging workspace for transactional geological steps.
// Allocated once per evolution/advance loop; vector capacities inside `trial` are reused
// across steps while immutable shared_ptr geometries are shared without copying.
struct GeologicalStepBuffers {
    Planet trial;
    tectonics::TectonicsScratch tectonicsScratch;
    spectral::SpectralWorkspace spectralWs;
    MantleFeedbackScratch feedbackScratch;
};

// Executes one geological step transactionally via double-buffered `trial` staging and O(1) swap
// commit. On rheology/flexure/CFL/non-finite failure, rolls back automatically (leaving `committed`
// untouched) and halves dt down to `committed.geologyPolicy.minDtYears` / `maxRetryHalvings`,
// checking `cancel` before every attempt and every retry halving.
GeologyStepStatus commitTransactionalStep(Planet& committed, double requestedDtYears,
                                          core::Workers* workers,
                                          GeologicalStepBuffers& buffers,
                                          const std::atomic<bool>* cancel = nullptr,
                                          const CompiledGeologyPipeline* pipeline = nullptr,
                                          GeologyObserver* observer = nullptr);

} // namespace derivean::planet
