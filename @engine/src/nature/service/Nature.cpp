#include "nature/service/Nature.hpp"
#include "threads/type/Threads.hpp"
#include "sphere/fn/SpherePlanet.hpp"

#include <algorithm>

namespace derivean {

Nature::Nature(NatureOptions options, const sim::SpherePlanet* checkpoint,
               const NatureProgressCallback& onProgress, const std::atomic<bool>* cancel) {
    const unsigned fastCount = options.threads ? options.threads : backgroundThreads();
    crew.emplace(fastCount, core::WorkerQos::Interactive, "derivean-fast");
    if (options.threads != 1) {
        const unsigned bgCount = options.threads ? std::clamp(options.threads, 1u, 2u) : efficiencyThreads();
        background.emplace(bgCount, core::WorkerQos::Background, "derivean-bg");
    }
    const sim::EvolutionProgressCallback evoProgress = onProgress
        ? sim::EvolutionProgressCallback([&](const sim::EvolutionProgress& p) {
              const double span = p.targetYears - p.startYears;
              const double ratio = span > 0.0 ? std::clamp((p.currentYears - p.startYears) / span, 0.0, 1.0) : 1.0;
              const char* stage = "Plate tectonics";
              if (!p.magmaOceanClosed) {
                  stage = p.hasOcean ? "Ocean condensation" : "Magma ocean cooling";
              } else if (!p.hasOcean) {
                  stage = p.surfaceKelvin > 1200.0 ? "Red giant remelting" : "Dry stagnant lid";
              } else if (p.surfaceKelvin > 335.0) {
                  stage = "Moist greenhouse";
              }
              onProgress({float(0.02 + 0.86 * ratio), stage, p.currentYears, p.targetYears});
          })
        : sim::EvolutionProgressCallback{};
    if (onProgress) onProgress({0.01f, "Initializing spherical mesh", 0.0, options.age});
    const bool usable = checkpoint && checkpoint->seed == options.seed && checkpoint->grid && checkpoint->grid->level == options.icoLevel;
    const double checkpointEffectiveAge = checkpoint ? (checkpoint->time + checkpoint->pendingYears) : -1.0;
    if (usable && options.checkpointPublished && std::abs(checkpointEffectiveAge - options.age) <= 1.0) {
        initialGeology = std::make_shared<const sim::SpherePlanet>(*checkpoint);
    } else {
        initialGeology = std::make_shared<const sim::SpherePlanet>(usable
            ? sim::seekSpherePlanet(*checkpoint, options.age, &*crew, evoProgress, cancel)
            : sim::evolveSpherePlanet(options.seed, options.age, options.icoLevel, &*crew, evoProgress, cancel));
    }
    if (cancel && cancel->load(std::memory_order_relaxed)) return;
    if (onProgress) onProgress({0.90f, "Atmosphere & ocean spin-up", options.age, options.age});
    sphere = sim::makeSphereWorld(*initialGeology, options.age, options.spectralT, &*crew);
    publishPlanetSnapshot();
    publishAirSnapshot();
}

void Nature::publishPlanetSnapshot() {
    planetSnapshot = std::make_shared<const sim::SpherePlanet>(sphere.planet);
}

void Nature::publishAirSnapshot() {
    airSnapshot = std::make_shared<const sim::SpectralAir>(sphere.air);
}

Nature::~Nature() {
    // Join all engine worker tasks before releasing `sphere` and `planetSnapshot`.
    background.reset();
    crew.reset();
}

} // namespace derivean
