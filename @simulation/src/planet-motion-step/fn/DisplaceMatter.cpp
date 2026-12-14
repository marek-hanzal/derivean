#include "planet-motion-step/fn/DisplaceMatter.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-motion-field/fn/StoreMotion.hpp"
#include "planet-motion/fn/MotionLayout.hpp"

namespace derivean::simulation::motion {
std::expected<std::vector<world::MaterialVolume>, MotionError> displaceMatter(const MotionStage& start,
                                                                              std::span<const CornerVectors> velocities,
                                                                              double durationSeconds) {
    auto result = start.matter->fields->extents;
    for (std::size_t point = 0; point < result.size(); ++point) {
        const auto& original = start.matter->fields->extents[point];
        const auto planes = volumePlanes(original);
        auto& next = result[point];
        double relativeDeformation = 0;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            next.cornersMeters[corner] =
                addVectors(original.cornersMeters[corner], scaleVector(velocities[point][corner], durationSeconds));
            if (!finitePosition(next.cornersMeters[corner])) {
                return std::unexpected(
                    MotionError{.reason = "nonfinite motion trajectory", .point = point, .shorterStepMayHelp = true});
            }
            const auto before = subtractVectors(original.cornersMeters[corner], original.cornersMeters.front());
            const auto after = subtractVectors(next.cornersMeters[corner], next.cornersMeters.front());
            relativeDeformation +=
                computeVectorLength(subtractVectors(after, before)) * computeVectorLength(planes[corner].inward);
        }
        // ||sum (delta x_i - delta x_0) tensor grad N_i|| < 1 excludes a singular intermediate tetrahedron.
        const auto initialVolume = materialVolumeCubicMeters(original);
        const auto nextVolume = materialVolumeCubicMeters(next);
        if (!(relativeDeformation < 3 * initialVolume) || !(nextVolume > 0) || !std::isfinite(nextVolume) ||
            std::abs(nextVolume - initialVolume) > 0.125 * initialVolume) {
            return std::unexpected(MotionError{
                .reason = "excessive swept deformation or compression", .point = point, .shorterStepMayHelp = true});
        }
    }
    return result;
}

std::expected<world::MatterView, MotionError> movedInventory(const MotionStage& start, std::uint64_t revision,
                                                             std::span<const world::MaterialVolume> extents,
                                                             std::span<const CornerVectors> velocities,
                                                             std::span<const MotionWork> work) {
    const auto layout = motionLayout(extents);
    if (!layout) {
        return std::unexpected(layout.error());
    }
    return storeMotion(*start.matter->fields, revision, extents, velocities, work, *layout);
}
} // namespace derivean::simulation::motion
