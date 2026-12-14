#include "planet-motion-field/fn/StoreMotion.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/fn/UniformComponentDensities.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <stdexcept>

namespace derivean::simulation::motion {
namespace {
using world::MaterialFieldQuantity;
using world::Vector3Double;

std::expected<CornerVectors, MotionError> cornerMomenta(const world::MaterialFields& fields, std::uint32_t point,
                                                        const CornerVectors& velocities) {
    const auto mass = world::componentMassKilograms(pointComponents(fields, point));
    const auto& volume = fields.extents[point];
    const auto uniform = world::hasOnlyNonMassGradients(pointFieldGradients(fields, point));
    CornerVectors momenta{};
    for (std::size_t corner = 0; corner < 4; ++corner) {
        double densityTimesVolume = mass;
        if (!uniform) {
            const auto trace = sampleMaterialField(fields, point, volume.cornersMeters[corner]);
            if (!trace) {
                return std::unexpected(MotionError{trace.error(), point});
            }
            densityTimesVolume = trace->densityKilogramsPerCubicMeter * materialVolumeCubicMeters(volume);
        }
        momenta[corner] = scaleVector(velocities[corner], densityTimesVolume);
    }
    return momenta;
}

void storeFields(world::MaterialPointInput& next, const world::MaterialVolume& previous,
                 std::span<const world::MaterialFieldGradient> gradients, const CornerVectors& momenta) {
    const auto volume = materialVolumeCubicMeters(next.extent);
    const auto faces = volumePlanes(next.extent);
    // Area vectors in S01 are twice the triangle area. Divide by 6V to get the barycentric derivatives.
    const auto gradient = [&](auto difference) {
        Vector3Double derivative{};
        for (std::size_t corner = 1; corner < 4; ++corner) {
            derivative = addVectors(derivative, scaleVector(faces[corner].inward, difference(corner) / (6 * volume)));
        }
        return derivative;
    };
    for (const auto& field : gradients) {
        if (field.quantity == MaterialFieldQuantity::componentMass ||
            field.quantity == MaterialFieldQuantity::internalEnergy) {
            auto transformed = field;
            if (previous.cornersMeters != next.extent.cornersMeters) {
                const auto ratio = materialVolumeCubicMeters(previous) / volume;
                transformed.derivativePerMeter = gradient([&](std::size_t corner) {
                    const auto edge = subtractVectors(previous.cornersMeters[corner], previous.cornersMeters.front());
                    return computeDotProduct(edge, field.derivativePerMeter) * ratio;
                });
            }
            next.fieldGradients.push_back(transformed);
        }
    }
    const auto store = [&](MaterialFieldQuantity quantity, double Vector3Double::* axis) {
        world::CompensatedSum total;
        for (const auto& momentum : momenta) {
            accumulate(total, 0.25 * (momentum.*axis));
        }
        next.momentumKilogramMetersPerSecond.*axis = combined(total);
        const auto derivative = gradient([&](std::size_t corner) {
            return (momenta[corner].*axis - momenta[0].*axis) / volume;
        });
        if (derivative != Vector3Double{}) {
            next.fieldGradients.push_back({quantity, 0, derivative});
        }
    };
    store(MaterialFieldQuantity::momentumX, &Vector3Double::coordinateX);
    store(MaterialFieldQuantity::momentumY, &Vector3Double::coordinateY);
    store(MaterialFieldQuantity::momentumZ, &Vector3Double::coordinateZ);
}
} // namespace

std::expected<world::MatterView, MotionError> storeMotion(const world::MaterialFields& previous, std::uint64_t revision,
                                                          std::span<const world::MaterialVolume> extents,
                                                          std::span<const CornerVectors> velocities,
                                                          std::span<const MotionWork> work,
                                                          world::SpatialLayout layout) try {
    const auto count = previous.extents.size();
    if (extents.size() != count || velocities.size() != count || (!work.empty() && work.size() != count)) {
        return std::unexpected(MotionError{"motion columns do not match material owners"});
    }
    std::vector<world::MaterialPointInput> points(count);
    for (std::uint32_t point = 0; point < count; ++point) {
        const auto mixture = pointComponents(previous, point);
        auto& next = points[point];
        next.extent = extents[point];
        next.components.assign(mixture.begin(), mixture.end());
        next.internalEnergyJoules = previous.internalEnergyJoules[point];
        if (!work.empty()) {
            next.internalEnergyJoules += work[point].pressureWorkJoules;
        }
        const auto momenta = cornerMomenta(previous, point, velocities[point]);
        if (!momenta) {
            return std::unexpected(momenta.error());
        }
        storeFields(next, previous.extents[point], pointFieldGradients(previous, point), *momenta);
    }
    auto matter = world::makeMatterView(points, revision, layout);
    if (!matter) {
        return std::unexpected(MotionError{std::move(matter.error())});
    }
    return std::move(*matter);
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"motion transfer exhausted storage"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"motion transfer capacity exceeded"});
}

std::expected<world::MatterView, MotionError> transferMotion(const world::MatterView& start) {
    if (!start || !start->fields) {
        return std::unexpected(MotionError{"motion transfer requires material fields"});
    }
    const auto& fields = *start->fields;
    const auto velocities = motionVelocities(fields);
    if (!velocities) {
        return std::unexpected(velocities.error());
    }
    return storeMotion(fields, fields.revision, fields.extents, *velocities, {}, start->layout);
}
} // namespace derivean::simulation::motion
