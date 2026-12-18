#pragma once

#include "planet-initialization/schema/PhysicsStage.hpp"

#include <cstdint>
#include <span>
#include <stop_token>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::simulation {
namespace history {
class CausalHistoryLedger;
}

namespace crustalTectonics {
struct PlanetaryMorphologyMemory;
}

namespace crustalSurface {
struct CrustalSurfaceState;
}

namespace planetEvolution {

struct PlanetStepInputs {
    planetInitialization::PhysicsStage physicsStage = planetInitialization::PhysicsStage::FullImpacts;
    core::WorkQueue* workQueue = nullptr;
    std::stop_token cancellation{};
    const crustalTectonics::PlanetaryMorphologyMemory* priorMorphologyMemory = nullptr;
    const crustalSurface::CrustalSurfaceState* priorCrustalSurface = nullptr;
    std::span<const double> priorColumnSkinTemperaturesKelvin{};
    // The run owner commits or rolls back these tentative events together with the returned state.
    history::CausalHistoryLedger* historyLedger = nullptr;
    std::uint64_t historyRunIdentifier = 0U;
    std::uint64_t historyPublishSequence = 0U;
};

} // namespace planetEvolution
} // namespace derivean::simulation
