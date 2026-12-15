#include "motion-contact/fn/DriftOpening.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
namespace {
using world::ExactPosition;
using world::faceCrossProduct;
using world::faceDifference;
using world::faceDotProduct;
using world::Vector3Double;
using Fraction = boost::multiprecision::cpp_rational;

world::MaterialVolume endpoint(const MotionStage& start, std::size_t owner, const CornerVectors& acceleration,
                               double durationSeconds) {
    auto volume = start.matter->fields->extents[owner];
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const auto kick = scaleVector(acceleration[corner], durationSeconds);
        const auto average = addVectors(start.mesh.velocities[owner][corner], scaleVector(kick, 0.5));
        auto& current = volume.cornersMeters[corner];
        current = addVectors(current, scaleVector(average, durationSeconds));
    }
    return volume;
}

// The face and its opposing tip coincide at s=0. Divide the cubic determinant by s.
// Its three Bernstein ordinates give the normal corrections needed for the whole chord.
double opening(const std::array<Vector3Double, 4>& first, const std::array<Vector3Double, 4>& last,
               Vector3Double direction, double durationSeconds) {
    const auto offset = [](const auto& points, std::size_t corner) {
        return faceDifference(world::exactPlanePosition(points[corner]), world::exactPlanePosition(points.front()));
    };
    const auto firstEdge = offset(first, 1), secondEdge = offset(first, 2), initial = offset(first, 3);
    const auto beginning = faceCrossProduct(firstEdge, secondEdge);
    const auto normal = world::exactPlanePosition(direction);
    if (faceDotProduct(beginning, initial) != 0 ||
        world::unitFaceNormal(beginning) != scaleVector(direction, faceDotProduct(beginning, normal).sign())) {
        return std::numeric_limits<double>::infinity();
    }
    const auto thirdEdge = offset(last, 1), fourthEdge = offset(last, 2), final = offset(last, 3);
    const auto middle =
        faceDifference(faceCrossProduct(firstEdge, fourthEdge), faceCrossProduct(secondEdge, thirdEdge));
    const auto end = faceCrossProduct(thirdEdge, fourthEdge);
    const auto scale = faceDotProduct(beginning, normal);
    const auto mixedScale = faceDotProduct(middle, normal), endScale = faceDotProduct(end, normal);
    if (scale == 0 || mixedScale.sign() != scale.sign() || endScale.sign() != scale.sign()) {
        return -std::numeric_limits<double>::infinity();
    }
    const Fraction lower = (faceDotProduct(beginning, final) + faceDotProduct(middle, initial)) / scale;
    const Fraction center = (faceDotProduct(middle, final) + faceDotProduct(end, initial)) / mixedScale;
    const Fraction upper = faceDotProduct(end, final) / endScale;
    const auto time = world::rationalCoordinate(durationSeconds);
    return world::roundRationalToBinary64(2 * std::min({lower, center, upper}) / (time * time));
}
} // namespace

// A bent face couples all its corners. Resolve a change in relative normal
// velocity after the half kick as well as a change of stored acceleration.
double driftReactionSpacing(const MotionMesh& mesh, const MotionContact& contact, const ContactConstraint& row,
                            std::span<const CornerVectors> acceleration, double seconds) {
    world::Vector3Double normal{};
    for (auto load : row[1]) {
        normal = addVectors(normal, load);
    }
    const auto magnitude = [&](std::size_t owner) {
        double maximum = 0;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto relative = subtractVectors(mesh.velocities[owner][corner], mesh.velocities[owner][0]);
            const auto speed = std::abs(computeDotProduct(relative, normal));
            maximum = std::max(
                {maximum, 2 * speed / seconds, std::abs(computeDotProduct(acceleration[owner][corner], normal))});
        }
        return maximum;
    };
    const double scale = std::max(magnitude(contact.firstPoint), magnitude(contact.secondPoint));
    return std::nextafter(scale, std::numeric_limits<double>::infinity()) - scale;
}

double driftOpening(const MotionStage& start, const MotionContact& contact, const ContactConstraint& row,
                    std::span<const CornerVectors> acceleration, double durationSeconds) {
    const std::array owners{contact.firstPoint, contact.secondPoint};
    const auto& original = start.matter->fields->extents;
    const std::array end{endpoint(start, owners[0], acceleration[owners[0]], durationSeconds),
                         endpoint(start, owners[1], acceleration[owners[1]], durationSeconds)};
    for (const auto& volume : end) {
        if (!std::ranges::all_of(volume.cornersMeters, world::finitePosition)) {
            return -std::numeric_limits<double>::infinity();
        }
    }
    if (!world::interiorsIntersect(end[0], end[1])) {
        return 0;
    }
    double rate = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        const auto other = 1 - side;
        if (std::ranges::count(row[other], Vector3Double{}) != 3) {
            continue;
        }
        const auto tip = std::ranges::find_if(row[other], [](Vector3Double load) {
            return load != Vector3Double{};
        });
        const auto index = static_cast<std::size_t>(tip - row[other].begin());
        for (std::size_t opposite = 0; opposite < 4; ++opposite) {
            if (row[side][opposite] != Vector3Double{}) {
                continue;
            }
            const auto sites = [&](const world::MaterialVolume& face, const world::MaterialVolume& vertex) {
                const auto& corners = face.cornersMeters;
                return std::array{corners[(opposite + 1) % 4], corners[(opposite + 2) % 4], corners[(opposite + 3) % 4],
                                  vertex.cornersMeters[index]};
            };
            const auto before = sites(original[owners[side]], original[owners[other]]);
            rate = std::min(rate, opening(before, sites(end[side], end[other]), *tip, durationSeconds));
        }
    }
    return rate;
}
} // namespace derivean::simulation::motion
