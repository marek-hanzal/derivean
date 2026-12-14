#include "gravity/fn/Gravity.hpp"
#include "gravity/fn/IntegrateGravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <stdexcept>

namespace derivean::simulation::gravity {
std::expected<GravityMechanics, GravityMechanicsError> gravityMechanicsWithDiagnostics(
    const GravityView& field, std::stop_token cancellation) try {
    if (!field) {
        return std::unexpected(GravityMechanicsError{"missing gravity field"});
    }
    const auto& extents = field->fields->extents;
    if (extents.empty()) {
        return GravityMechanics{field, {}, 0};
    }
    auto result = integrateGravityWithDiagnostics(field, cancellation);
    if (!result) {
        return result;
    }
    if (result->field != field || result->volumes.size() != extents.size()) {
        return std::unexpected(GravityMechanicsError{"gravity interactions do not match the requested field"});
    }
    if (!std::isfinite(result->potentialEnergyJoules) || result->potentialEnergyJoules >= 0) {
        return std::unexpected(GravityMechanicsError{"invalid gravitational potential energy in joules"});
    }
    for (std::size_t point = 0; point < extents.size(); ++point) {
        const auto& volume = result->volumes[point];
        if (!world::finitePosition(volume.centroidMeters) ||
            volume.centroidMeters != world::volumeCentroid(extents[point]) ||
            !world::finitePosition(volume.meanAccelerationMetersPerSecondSquared) ||
            !world::finitePosition(volume.forceNewtons) ||
            !world::finitePosition(volume.torqueAboutCentroidNewtonMeters) || !std::isfinite(volume.selfEnergyJoules) ||
            volume.selfEnergyJoules >= 0) {
            return std::unexpected(
                GravityMechanicsError{"invalid gravity interaction for source " + std::to_string(point), point});
        }
    }
    return result;
} catch (const std::bad_alloc&) {
    return std::unexpected(GravityMechanicsError{"gravity interaction allocation failed"});
} catch (const std::length_error&) {
    return std::unexpected(GravityMechanicsError{"gravity interactions exceed storage capacity"});
}

std::expected<GravityMechanics, std::string> gravityMechanics(const GravityView& field) {
    return gravityMechanicsWithDiagnostics(field).transform_error([](GravityMechanicsError&& failure) {
        return std::move(failure.reason);
    });
}
} // namespace derivean::simulation::gravity
