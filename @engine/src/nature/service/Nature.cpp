#include "nature/service/Nature.hpp"
#include "threads/type/Threads.hpp"

namespace derivean {

Nature::Nature(NatureOptions options) {
    crew.emplace(options.threads ? options.threads : backgroundThreads());
    sphere = sim::makeSphereWorld(options.seed, options.age, options.icoLevel, options.spectralT, &*crew);
    publishPlanetSnapshot();
}

void Nature::publishPlanetSnapshot() {
    planetSnapshot = std::make_shared<const sim::SpherePlanet>(sphere.planet);
}

Nature::~Nature() {
    // Join all engine worker tasks before releasing `sphere` and `planetSnapshot`.
    crew.reset();
}

} // namespace derivean
