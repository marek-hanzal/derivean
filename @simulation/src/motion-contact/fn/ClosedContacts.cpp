#include "motion-contact/fn/ClosedContacts.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "moving-contact/fn/RadialSeparation.hpp"
#include "planet-motion-force/fn/SolveInertia.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include <algorithm>
#include <map>
#include <numeric>

namespace derivean::simulation::motion {
namespace {
using Position = std::array<double, 3>;
using Geometry = std::array<Position, 4>;

Geometry geometry(const world::MaterialVolume& volume) {
    Geometry key;
    std::ranges::transform(volume.cornersMeters, key.begin(), [](world::Vector3Double point) {
        return Position{point.coordinateX, point.coordinateY, point.coordinateZ};
    });
    std::ranges::sort(key);
    return key;
}

bool continuous(const std::vector<world::MaterialVolume>& volumes, const MotionMesh& mesh) {
    if (mesh.components.empty() || !std::ranges::all_of(mesh.components, [&](auto component) {
            return component == mesh.components.front();
        })) {
        return false;
    }
    std::map<Position, std::size_t> nodes;
    for (std::size_t point = 0; point < volumes.size(); ++point) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto& position = volumes[point].cornersMeters[corner];
            const Position key{position.coordinateX, position.coordinateY, position.coordinateZ};
            const auto node = mesh.nodes[point][corner];
            if (nodes.try_emplace(key, node).first->second != node) {
                return false;
            }
        }
    }
    return world::moving::radialSeparation(volumes, volumes);
}
} // namespace

bool validContactMesh(const world::MatterView& atContact, const MotionMesh& mesh, std::span<const double> masses,
                      std::span<const CornerVectors> velocities) {
    const auto count = mesh.nodes.size();
    if (!atContact || !atContact->fields || count != atContact->fields->extents.size() || masses.size() != count ||
        velocities.size() != count || mesh.nodeCount > count * 4) {
        return false;
    }
    std::vector<bool> used(mesh.nodeCount);
    for (std::size_t point = 0; point < count; ++point) {
        if (!(masses[point] > 0) || !std::isfinite(masses[point]) ||
            !std::ranges::all_of(velocities[point], world::finitePosition)) {
            return false;
        }
        for (auto node : mesh.nodes[point]) {
            if (node >= mesh.nodeCount) {
                return false;
            }
            used[node] = true;
        }
    }
    return std::ranges::find(used, false) == used.end();
}

std::expected<std::vector<ContactPatch>, MotionError> closedContacts(
    const world::MatterView& matter, const MotionMesh& mesh, std::span<const MotionContact> impacts,
    std::span<const world::MaterialVolume> trajectoryEnd, std::stop_token cancellation) {
    const auto& volumes = matter->fields->extents;
    const auto count = volumes.size();
    if (mesh.components.size() != count || mesh.nodes.size() != count || mesh.neighbors.size() != count) {
        return std::unexpected(MotionError{"incomplete contact mesh"});
    }
    std::vector<ContactPatch> patches;
    if (impacts.empty() && continuous(volumes, mesh)) {
        return patches;
    }
    std::vector<Geometry> keys(count);
    std::ranges::transform(volumes, keys.begin(), geometry);
    std::vector<std::size_t> order(count);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::sort(order, [&](auto first, auto second) {
        return keys[first] < keys[second];
    });

    // A witness is valid only for the proposed path. Never extrapolate it to a different open gap.
    if (!trajectoryEnd.empty()) {
        for (const auto& impact : impacts) {
            const auto first = impact.firstPoint, second = impact.secondPoint;
            auto rows =
                contactConstraints(matter, impact, trajectoryEnd, mesh.components[first] == mesh.components[second]);
            if (!rows || rows->empty()) {
                return std::unexpected(rows ? MotionError{"contact requires a shorter drift", first, 0, {}, false, true}
                                            : rows.error());
            }
            patches.push_back({impact, std::move(*rows), true});
        }
    }
    const auto samePair = [](const MotionContact& first, const MotionContact& second) {
        return std::minmax(first.firstPoint, first.secondPoint) == std::minmax(second.firstPoint, second.secondPoint);
    };
    // A swept impulse can activate another resting pair. Retain all exact supports for the coupled solve.
    std::vector<world::SpaceBox> bounds(count);
    std::ranges::transform(volumes, bounds.begin(), world::volumeBounds);
    for (auto current = order.begin(); current != order.end(); ++current) {
        const auto first = *current;
        if (cancellation.stop_requested()) {
            return std::unexpected(MotionError{"contact assembly cancelled", first});
        }
        for (auto other = current + 1; other != order.end(); ++other) {
            const auto second = *other;
            if (bounds[second].lowerMeters.coordinateX > bounds[first].upperMeters.coordinateX) {
                break;
            }
            if (!world::boxesOverlap(bounds[first], bounds[second], true) ||
                std::ranges::find(mesh.neighbors[first], second) != mesh.neighbors[first].end()) {
                continue;
            }
            const MotionContact pair{0, first, second, {}, {}};
            if (!trajectoryEnd.empty() && std::ranges::any_of(impacts, [&](const auto& impact) {
                    return samePair(pair, impact);
                })) {
                continue;
            }
            auto rows = contactConstraints(matter, pair, {}, mesh.components[first] == mesh.components[second]);
            if (!rows) {
                return std::unexpected(rows.error());
            }
            if (!rows->empty()) {
                patches.push_back({pair, std::move(*rows)});
            }
        }
    }
    for (const auto& impact : impacts) {
        if (std::ranges::none_of(patches, [&](const ContactPatch& patch) {
                return samePair(patch.contact, impact);
            })) {
            return std::unexpected(MotionError{"impact requires closed material support", impact.firstPoint});
        }
    }
    if (!trajectoryEnd.empty()) {
        std::ranges::sort(patches, {}, [&](const ContactPatch& patch) {
            return std::minmax(keys[patch.contact.firstPoint], keys[patch.contact.secondPoint]);
        });
    }
    return patches;
}

double normalRateResolution(const MotionContact& contact, const ContactConstraint& constraint,
                            std::span<const world::MaterialVolume> extents, std::span<const CornerVectors> velocities) {
    double total = 0;
    const std::array owners{contact.firstPoint, contact.secondPoint};
    for (std::size_t side = 0; side < 2; ++side) {
        const auto owner = owners[side];
        const auto bound = velocityResolution(extents[owner], velocities[owner]);
        for (const auto& load : constraint[side]) {
            for (auto member : world::coordinateAxes) {
                total += std::abs(load.*member) * (bound.*member);
            }
        }
    }
    return total;
}

double normalRate(const MotionContact& contact, const ContactConstraint& constraint,
                  std::span<const CornerVectors> rates) {
    const auto& first = rates[contact.firstPoint];
    const auto& second = rates[contact.secondPoint];
    const auto anchor = std::ranges::max_element(constraint[0], {}, world::computeVectorLengthSquared);
    const auto reference = first[anchor - constraint[0].begin()];
    world::CompensatedSum result;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        accumulate(result, computeDotProduct(constraint[0][corner], subtractVectors(first[corner], reference)));
        accumulate(result, computeDotProduct(constraint[1][corner], subtractVectors(second[corner], reference)));
    }
    return combined(result);
}

std::expected<std::vector<CornerVectors>, MotionError> contactResponse(const MotionContact& contact,
                                                                       const ContactConstraint& constraint,
                                                                       const MotionMesh& mesh,
                                                                       std::span<const double> massesKilograms) {
    std::vector<CornerVectors> loads(mesh.nodes.size());
    loads[contact.firstPoint] = constraint[0];
    loads[contact.secondPoint] = constraint[1];
    return solveInertia(mesh, massesKilograms, loads);
}
} // namespace derivean::simulation::motion
