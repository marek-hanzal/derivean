#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"

#include "material/fn/BlackbodyRadiation.hpp"

namespace derivean::render::world {

glm::vec3 computeSurfaceEmissionRadiance(double temperatureKelvin) noexcept {
    // Match the thermal-globe reference exposure at 1800 K. See rendering credits.
    static const double exposureScale = [] {
        const auto reference = simulation::material::computeBlackbodyLinearRgb(1800.0);
        return 0.54 /
               (0.2126 * reference.redChannel + 0.7152 * reference.greenChannel + 0.0722 * reference.blueChannel);
    }();
    const auto radiance = simulation::material::computeBlackbodyLinearRgb(temperatureKelvin);
    return glm::vec3(glm::dvec3{radiance.redChannel, radiance.greenChannel, radiance.blueChannel} * exposureScale);
}

} // namespace derivean::render::world
