#include "nature/service/Nature.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "threads/type/Threads.hpp"

#include <algorithm>

namespace derivean {

Nature::Nature(NatureOptions options, const planet::Planet* checkpoint,
               const NatureProgressCallback& onProgress, const std::atomic<bool>* cancel) {
    const unsigned pCores = backgroundThreads();
    // Workers participates on the calling thread, so reserve 1 P-core for main/UI/Metal.
    const unsigned defaultFast = pCores >= 4 ? (pCores - 2) : (pCores > 1 ? pCores - 1 : 1);
    const unsigned fastCount = options.threads ? options.threads : defaultFast;
    crew.emplace(fastCount, core::WorkerQos::Interactive, "derivean-fast");
    if (options.threads != 1) {
        const unsigned bgCount = options.threads ? std::clamp(options.threads, 1u, 2u) : efficiencyThreads();
        background.emplace(bgCount, core::WorkerQos::Background, "derivean-bg");
    }
    const planet::EvolutionProgressCallback evoProgress = onProgress
        ? planet::EvolutionProgressCallback([&](const planet::EvolutionProgress& p) {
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
        : planet::EvolutionProgressCallback{};
    if (onProgress) onProgress({0.01f, "Initializing spherical mesh", 0.0, options.age});
    const std::optional<planet::PlanetSummary> ckSummary = checkpoint
        ? std::optional{planet::planetMeta(*checkpoint)}
        : std::nullopt;
    const bool usable = checkpoint && ckSummary && ckSummary->seed == options.seed
        && planet::matchesProductionProfile(*checkpoint);
    const double checkpointEffectiveAge = ckSummary ? (ckSummary->ageYears + ckSummary->pendingYears) : -1.0;
    if (usable && options.checkpointPublished && std::abs(checkpointEffectiveAge - options.age) <= 1.0) {
        initialGeology = std::make_shared<const planet::Planet>(*checkpoint);
    } else {
        initialGeology = std::make_shared<const planet::Planet>(usable
            ? planet::seekPlanet(*checkpoint, options.age, &*crew, evoProgress, cancel)
            : planet::evolveStandardPlanet(options.seed, options.age, &*crew, evoProgress, cancel));
    }
    if (cancel && cancel->load(std::memory_order_relaxed)) return;
    if (onProgress) onProgress({0.90f, "Atmosphere & ocean spin-up", options.age, options.age});
    sphere = planet::makeWorld(*initialGeology, options.age, options.spectralT, &*crew);
    publishPlanetSnapshot();
    publishAirSnapshot();
}

void Nature::publishPlanetSnapshot() {
    planetSnapshot = std::make_shared<const planet::Planet>(sphere.planet);
    planetSnapshotRevision = sphere.snapshotRevision;
}

void Nature::publishAirSnapshot() {
    airSnapshot = std::make_shared<const weather::SpectralAir>(sphere.air);
}

Nature::~Nature() {
    // Join all engine worker tasks before releasing `sphere` and `planetSnapshot`.
    background.reset();
    crew.reset();
}

} // namespace derivean
