#include "planet-motion-step/fn/PredictMiddle.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-motion-step/fn/DisplaceMatter.hpp"
#include <algorithm>

namespace derivean::simulation::motion {
std::expected<std::optional<MotionStage>, MotionError> predictMiddle(const MotionStage& start, std::uint64_t revision,
                                                                     std::span<const world::MaterialVolume> volumes,
                                                                     MaterialProvider material,
                                                                     std::stop_token cancellation) {
    const auto& original = start.matter->fields->extents;
    if (std::ranges::equal(original, volumes, {}, &world::MaterialVolume::cornersMeters,
                           &world::MaterialVolume::cornersMeters)) {
        return std::nullopt;
    }
    std::vector<MotionWork> prediction(volumes.size());
    for (std::size_t point = 0; point < volumes.size(); ++point) {
        const double change = materialVolumeCubicMeters(volumes[point]) - materialVolumeCubicMeters(original[point]);
        prediction[point].pressureWorkJoules = -start.material.states[point].pressurePascals * change;
    }
    const auto candidate = movedInventory(start, revision, volumes, start.mesh.velocities, prediction);
    if (!candidate) {
        return std::unexpected(candidate.error());
    }
    return evaluateStage(*candidate, material, cancellation);
}
} // namespace derivean::simulation::motion
