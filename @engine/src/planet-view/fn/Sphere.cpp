#include "planet-view/fn/Sphere.hpp"
#include "matter-sphere/fn/ReadMatterSphere.hpp"

namespace derivean::engine::planetView {
std::expected<world::MatterSphereReading, std::string> inspectMatterSphere(const Source& source,
                                                                           world::Vector3Double centerMeters,
                                                                           double radiusMeters) {
    return world::readMatterSphere(source.matter, centerMeters, radiusMeters);
}
} // namespace derivean::engine::planetView
