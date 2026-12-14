#include "hydrostatic-balance/fn/PressureForces.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <map>
#include <numbers>
#include <numeric>
#include <tuple>

namespace derivean::simulation::hydrostatic::balance {
namespace {
using world::Vector3Double;

double radiusMeters(double volumeCubicMeters) {
    return std::cbrt(volumeCubicMeters * (0.75 / std::numbers::pi));
}

// A shell face is acute. Its nearest point is the orthogonal projection of the origin.
void measureFace(OccupiedShell& shell, const world::MaterialVolume& volume) {
    const auto& corners = volume.cornersMeters;
    const auto normal = normalizeVector(world::volumePlanes(volume)[0].inward);
    const auto nearest = scaleVector(normal, computeDotProduct(normal, corners[1]));
    if (shell.closestSurfaceMeters == Vector3Double{} ||
        computeVectorLengthSquared(nearest) < computeVectorLengthSquared(shell.closestSurfaceMeters)) {
        shell.closestSurfaceMeters = nearest;
    }
    for (std::size_t corner = 1; corner < corners.size(); ++corner) {
        if (computeVectorLengthSquared(corners[corner]) > computeVectorLengthSquared(shell.farthestSurfaceMeters)) {
            shell.farthestSurfaceMeters = corners[corner];
        }
    }
}

double density(const gravity::GravityField& source, std::size_t point) {
    return source.massesKilograms[point] / materialVolumeCubicMeters(source.fields->extents[point]);
}

// Interpolate the recovered pressure in the integral of density against squared radius.
// The two samples are on opposite sides of the actual shared face (docs/hydrostatic-balance.md).
double interfacePressure(const gravity::GravityField& source, std::span<const double> pressures,
                         const OccupiedShell& inner, const OccupiedShell& outer, std::size_t face) {
    const auto below = inner.firstPoint + (face + 1) * inner.pointsPerFace - 1;
    const auto above = outer.firstPoint + face * outer.pointsPerFace;
    const double radius = inner.outerRadiusMeters;
    const double lowerWeight =
        density(source, below) * (radius - inner.halfVolumeRadiusMeters) * (radius + inner.halfVolumeRadiusMeters);
    const double upperWeight =
        density(source, above) * (outer.halfVolumeRadiusMeters - radius) * (outer.halfVolumeRadiusMeters + radius);
    return std::lerp(pressures[below], pressures[above], lowerWeight / (lowerWeight + upperWeight));
}

auto coordinates(Vector3Double point) {
    return std::tuple{point.coordinateX, point.coordinateY, point.coordinateZ};
}

auto faceKey(const world::BoundaryPlane& plane) {
    const auto& corners = plane.cornersMeters;
    return std::array{coordinates(corners[0]), coordinates(corners[1]), coordinates(corners[2])};
}

using PendingFaces = std::map<decltype(faceKey(world::BoundaryPlane{})), std::pair<std::size_t, double>>;

// S01 orients the area towards this point and supplies twice the triangle area.
bool addTraction(PendingFaces& pending, std::span<Vector3Double> forces, std::size_t point,
                 const world::BoundaryPlane& plane, double pressurePascals) {
    const auto [entry, first] = pending.try_emplace(faceKey(plane), point, pressurePascals);
    if (!first) {
        const auto [neighbor, otherPressure] = entry->second;
        const double sharedPressure = std::midpoint(pressurePascals, otherPressure);
        const auto force = scaleVector(plane.inward, 0.5 * sharedPressure);
        forces[point] = addVectors(forces[point], force);
        forces[neighbor] = subtractVectors(forces[neighbor], force);
        pending.erase(entry);
    }
    return pressurePascals > 0 && std::isfinite(pressurePascals);
}
} // namespace

std::expected<std::vector<OccupiedShell>, BalanceError> measureShells(const gravity::GravityField& source,
                                                                      std::span<const std::size_t> layerByPoint) {
    const auto& extents = source.fields->extents;
    const auto faces = std::ranges::find_if(layerByPoint,
                                            [](auto layer) {
                                                return layer != 0;
                                            }) -
                       layerByPoint.begin();
    if (faces == 0) {
        return std::unexpected(BalanceError{"missing central hydrostatic volumes", 0});
    }
    world::CompensatedSum mass, volume;
    std::vector<OccupiedShell> shells;
    for (std::size_t start = 0; start < extents.size();) {
        const std::size_t width = start == 0 ? 1 : 3;
        const auto count = width * faces;
        if (extents.size() - start < count) {
            return std::unexpected(BalanceError{"incomplete hydrostatic shell", start});
        }
        const double previousVolume = combined(volume);
        OccupiedShell shell{start, width, radiusMeters(previousVolume), 0, 0, 0, {}, {}};
        for (auto point = start; point < start + count; ++point) {
            if (layerByPoint[point] != shells.size() ||
                (start == 0 && extents[point].cornersMeters[0] != Vector3Double{})) {
                return std::unexpected(BalanceError{"unexpected shell or center in hydrostatic mesh", point});
            }
            accumulate(volume, materialVolumeCubicMeters(extents[point]));
            accumulate(mass, source.massesKilograms[point]);
            if ((point - start + 1) % width == 0) {
                measureFace(shell, extents[point]);
            }
        }
        shell.halfVolumeRadiusMeters = radiusMeters(std::midpoint(previousVolume, combined(volume)));
        shell.outerRadiusMeters = radiusMeters(combined(volume));
        shell.enclosedMassKilograms = combined(mass);
        if (!(shell.innerRadiusMeters < shell.halfVolumeRadiusMeters &&
              shell.halfVolumeRadiusMeters < shell.outerRadiusMeters && std::isfinite(shell.outerRadiusMeters) &&
              std::isfinite(shell.enclosedMassKilograms))) {
            return std::unexpected(BalanceError{"unresolved shell volume or enclosed mass", start});
        }
        shells.push_back(shell);
        start += count;
    }
    return shells;
}

std::expected<std::vector<Vector3Double>, BalanceError> pressureForces(
    const gravity::GravityField& source, std::span<const OccupiedShell> shells,
    std::span<const double> recoveredPressurePascals) {
    const auto& extents = source.fields->extents;
    const auto faceCount = shells.size() > 1 ? shells[1].firstPoint : extents.size();
    std::vector<Vector3Double> forces(extents.size());
    PendingFaces pending;
    for (std::size_t face = 0; face < faceCount; ++face) {
        double innerPressure = 0;
        for (std::size_t layer = 0; layer < shells.size(); ++layer) {
            const auto& shell = shells[layer];
            const bool surface = layer + 1 == shells.size();
            const auto start = shell.firstPoint + face * shell.pointsPerFace;
            const double outerPressure =
                surface ? 0 : interfacePressure(source, recoveredPressurePascals, shell, shells[layer + 1], face);
            const double middle = (shell.halfVolumeRadiusMeters - shell.innerRadiusMeters) /
                                  (shell.outerRadiusMeters - shell.innerRadiusMeters);
            if (layer == 0) {
                // A regular central pressure has zero first derivative at the origin.
                innerPressure =
                    outerPressure + (recoveredPressurePascals[start] - outerPressure) / (1 - middle * middle);
            }
            for (std::size_t offset = 0; offset < shell.pointsPerFace; ++offset) {
                const auto point = start + offset;
                const double pressure = recoveredPressurePascals[point];
                if (!(innerPressure > pressure && pressure > outerPressure)) {
                    return std::unexpected(BalanceError{"pressure must decrease across the occupied shell", point});
                }
                const double curvature =
                    (pressure - std::lerp(innerPressure, outerPressure, middle)) / (middle * (1 - middle));
                // [0,A,B,C] or [a,b,c,A], [b,c,A,B], [c,A,B,C]. See hydrostatic-geometry.md.
                const std::size_t outerCorners = layer == 0 ? 3 : offset + 1;
                const auto planes = volumePlanes(extents[point]);
                for (std::size_t opposite = 0; opposite < planes.size(); ++opposite) {
                    const auto onOuter = outerCorners - (opposite >= 4 - outerCorners ? 1 : 0);
                    if (onOuter == 3 && surface) {
                        continue; // Exactly zero external pressure.
                    }
                    // Area means of the radial fraction and its quadratic bubble on a mixed triangle.
                    const double mean = std::lerp(innerPressure, outerPressure, onOuter / 3.0) +
                                        (onOuter == 1 || onOuter == 2 ? curvature / 6 : 0);
                    if (!addTraction(pending, forces, point, planes[opposite], mean)) {
                        return std::unexpected(BalanceError{"invalid reconstructed face pressure", point});
                    }
                }
            }
            innerPressure = outerPressure;
        }
    }
    if (!pending.empty()) {
        return std::unexpected(BalanceError{"unpaired interior hydrostatic face", pending.begin()->second.first});
    }
    return forces;
}
} // namespace derivean::simulation::hydrostatic::balance
