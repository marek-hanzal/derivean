#include "nature/service/Nature.hpp"
#include "threads/type/Threads.hpp"

#include <algorithm>

namespace derivean {

Nature::Nature(NatureOptions options) {
    const unsigned fastCount = options.threads ? options.threads : backgroundThreads();
    crew.emplace(fastCount, sim::WorkerQos::Interactive, "derivean-fast");
    if (options.threads != 1) {
        const unsigned bgCount = options.threads ? std::clamp(options.threads, 1u, 2u) : efficiencyThreads();
        background.emplace(bgCount, sim::WorkerQos::Background, "derivean-bg");
    }
    sphere = sim::makeSphereWorld(options.seed, options.age, options.icoLevel, options.spectralT, &*crew);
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
