#include "planet-motion/fn/RecoverMotionMaterial.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "motion-material/fn/MaterialEquilibrium.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <format>

namespace derivean::simulation::motion {
std::expected<MotionMaterial, MotionError> recoverMotionMaterial(const world::MaterialFields& fields,
                                                                 std::stop_token cancellation) {
    const std::size_t count = fields.extents.size();
    if (cancellation.stop_requested()) {
        return std::unexpected(MotionError{"Material recovery cancelled"});
    }
    if (fields.internalEnergyJoules.size() != count || fields.componentOffsets.size() != count + 1 ||
        fields.componentOffsets.front() != 0 || fields.componentOffsets.back() != fields.components.size()) {
        return std::unexpected(MotionError{"Incomplete volume, energy or composition data for motion"});
    }
    // A single thermal sample cannot bound an entire affine density/energy field.
    // Affine momentum does not enter the local equation of state.
    std::size_t nextGradient = 0;
    for (const auto& range : fields.fieldGradientRanges) {
        if (range.point >= count || range.offset != nextGradient ||
            range.count > fields.fieldGradients.size() - range.offset) {
            return std::unexpected(MotionError{"Invalid motion field gradient range", range.point});
        }
        const auto gradients = std::span(fields.fieldGradients).subspan(range.offset, range.count);
        if (thermal::hasThermodynamicFieldGradients(gradients)) {
            return std::unexpected(
                MotionError{"Affine composition or internal energy requires spatial S04 integration", range.point});
        }
        nextGradient += range.count;
    }
    if (nextGradient != fields.fieldGradients.size()) {
        return std::unexpected(MotionError{"Missing material field gradient range"});
    }
    const std::array laws{thermodynamics::ironLaw(), thermodynamics::forsteriteLaw()};
    MotionMaterial result;
    result.states.reserve(count);
    result.soundSpeedMetersPerSecond.reserve(count);
    for (std::size_t point = 0; point < count; ++point) {
        if (cancellation.stop_requested()) {
            return std::unexpected(MotionError{"Material recovery cancelled", point});
        }
        if (fields.componentOffsets[point + 1] <= fields.componentOffsets[point] ||
            fields.componentOffsets[point + 1] > fields.components.size()) {
            return std::unexpected(MotionError{"Invalid component range for material recovery", point});
        }
        const auto components = world::pointComponents(fields, point);
        const auto composition = thermodynamics::mixture::bindComposition(components, laws);
        const double volume = world::materialVolumeCubicMeters(fields.extents[point]);
        const double energy = fields.internalEnergyJoules[point];
        const auto reject = [&](const thermodynamics::ThermodynamicError& failure) {
            auto reason = std::format("Material at {} m³ and {} J", volume, energy);
            for (const auto& component : components) {
                reason += std::format(", component {} {} kg", component.component, component.kilograms);
            }
            return std::unexpected(MotionError{
                .reason = reason + " — " + failure.reason,
                .point = point,
                .materialLimit = failure.failure == thermodynamics::ThermodynamicFailure::unsupportedState});
        };
        if (!composition) {
            return reject(composition.error());
        }
        auto state = recoverEquilibrium(components, laws, *composition, {volume, energy});
        if (!state) {
            return reject(state.error());
        }
        const auto speed = acousticSpeed(components, laws, *composition, *state);
        if (!speed) {
            return reject(speed.error());
        }
        result.states.push_back(std::move(*state));
        result.soundSpeedMetersPerSecond.push_back(*speed);
    }
    return result;
}
} // namespace derivean::simulation::motion
