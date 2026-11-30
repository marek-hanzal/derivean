#include "nature/service/Nature.hpp"
#include "threads/type/Threads.hpp"
#include "sphere/fn/SpherePlanet.hpp"

#include <algorithm>

namespace derivean {

Nature::Nature(NatureOptions options, const sim::SpherePlanet* checkpoint) {
    const unsigned fastCount = options.threads ? options.threads : backgroundThreads();
    crew.emplace(fastCount, sim::WorkerQos::Interactive, "derivean-fast");
    if (options.threads != 1) {
        const unsigned bgCount = options.threads ? std::clamp(options.threads, 1u, 2u) : efficiencyThreads();
        background.emplace(bgCount, sim::WorkerQos::Background, "derivean-bg");
    }
    const bool usable = checkpoint && checkpoint->seed == options.seed && checkpoint->grid->level == options.icoLevel;
    initialGeology = std::make_shared<const sim::SpherePlanet>(usable
        ? sim::seekSpherePlanet(*checkpoint, options.age, &*crew)
        : sim::evolveSpherePlanet(options.seed, options.age, options.icoLevel, &*crew));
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
