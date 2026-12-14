#include "SimulationTestSupport.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "matter/ControlVolumes.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <format>
#include <numbers>

namespace derivean::simulation::test {
namespace {
using namespace world;

// Extrude the symmetric XZ profile to the volume of a sphere of radius 5000 m.
MatterView dryBasin() {
    constexpr double quadrantArea = 400 * 3800 + 1140 * (3800 + 4940) / 2.0 + 3460 * 4940;
    constexpr double width = std::numbers::pi * 5000 * 5000 * 5000 / (3 * quadrantArea);
    constexpr std::array boundaries{-5000., -1540., -400., 400., 1540., 5000.};
    const auto surface = [](double horizontal) {
        return std::clamp(3400 + std::abs(horizontal), 3800., 4940.);
    };
    ControlPoints points;
    for (std::size_t edge = 1; edge < boundaries.size(); ++edge) {
        const double left = boundaries[edge - 1];
        const auto component = static_cast<std::uint32_t>(edge < 3 ? 3 - edge : edge - 3);
        appendLayer(
            points, left, boundaries[edge] - left,
            [&](double horizontal) {
                return -surface(horizontal);
            },
            surface,
            [component](MaterialVolume extent) {
                for (auto& vertex : extent.cornersMeters) {
                    vertex.coordinateY = (vertex.coordinateY - 0.5) * width;
                }
                return MaterialPointInput{extent, {{component, materialVolumeCubicMeters(extent)}}, 0, {}};
            });
    }
    return makeMatterView(points, 18, {{{-6000, -6000, -6000}, {6000, 6000, 6000}}, 2500, 10000}).value();
}

void compareSection(int& failures, const MatterView& view, const SurfaceCrossing& hit, std::uint32_t component) {
    // A tangent patch of the actual free face, 100 m per coordinate in XY. Its +Z side is occupied.
    const Vector3Double horizontal{100, 0, component == 1 ? -100. : 0.};
    const Vector3Double vertical{0, 100, 0};
    const auto origin = subtractVectors(hit.positionMeters, scaleVector(addVectors(horizontal, vertical), 0.5));
    const auto inside = readSection(view, {origin, horizontal, vertical, true}).value();
    const auto outside = readSection(view, {origin, horizontal, vertical, false}).value();
    requireSimulationCondition(failures,
                               outside.patches.empty() && inside.fields == view->fields &&
                                   std::ranges::any_of(inside.patches,
                                                       [&](const SectionPatch& patch) {
                                                           return patch.point == hit.point;
                                                       }),
                               "one-sided S01 section and ray agree on exposed point and vacuum");
    requireSimulationNear(failures, "area of tangent patch in the selected material", componentArea(inside, component),
                          100 * computeVectorLength(horizontal), 1e-8, "m2");
}

void checkBasin(int& failures) {
    const auto view = dryBasin();
    const auto reference = measureSurfaceReference(view).value();
    requireSimulationNear(failures, "symmetric basin", computeVectorLength(reference.centerOfMassMeters), 0, 1e-10,
                          "m");
    requireSimulationNear(failures, "radius from occupied volume", reference.radiusMeters, 5000, 1e-10, "m");
    constexpr std::array<Vector3Double, 3> sites{{{0, 0, -3800}, {1400, 0, -4800}, {1920, 0, -4940}}};
    constexpr std::array heights{-1200., 0., 300.};
    std::array<SurfaceRayReading, 3> original;
    for (const double increase : {0., 200.}) {
        auto shifted = reference;
        shifted.radiusMeters += increase;
        std::array<double, 3> measured{};
        for (std::uint32_t site = 0; site < sites.size(); ++site) {
            const auto position = sites[site];
            const auto ray = readSurfaceRay(view, scaleVector(position, 2), scaleVector(position, -1)).value();
            const auto& hit = ray.crossings.at(0);
            requireSimulationCondition(failures,
                                       ray.crossings.size() == 2 && hit.entering && hit.positionMeters == position &&
                                           pointComponents(*ray.fields, hit.point).front().component == site,
                                       "radial pick at twice the site radius finds the intended free face");
            if (increase == 0) {
                original[site] = ray;
                compareSection(failures, view, hit, site);
            } else {
                requireSimulationCondition(
                    failures, ray.fields == original[site].fields && ray.crossings == original[site].crossings,
                    "same inventory and every crossing unchanged after moving height zero");
            }
            measured[site] = signedHeightMeters(shifted, hit.positionMeters);
            requireSimulationNear(failures, std::format("site {}, reference +{} m", site, increase).c_str(),
                                  measured[site], heights[site] - increase, 1e-10, "m");
        }
        requireSimulationNear(failures, "rim above floor", measured[2] - measured[0], 1500, 1e-10, "m");
        requireSimulationNear(failures, "depth at exposed floor",
                              readRadialDepth(view, shifted, sites[0]).value().value(), 0, 1e-10, "m");
        requireSimulationNear(failures, "depth inside floor",
                              readRadialDepth(view, shifted, {0, 0, -3700}).value().value(), 100, 1e-10, "m");
        const Vector3Double air{0, 0, -4400};
        requireSimulationCondition(
            failures, !readPosition(view, air).value().material && !readRadialDepth(view, shifted, air).value(),
            "point 600 m above the floor is vacuum without depth");
        const auto downward = readSurfaceRay(view, air, {0, 0, 1}).value();
        requireSimulationCondition(failures,
                                   downward.crossings.at(0).positionMeters == sites[0] &&
                                       downward.crossings.at(0).distanceMeters == 600,
                                   "a ray starting in vacuum below height zero reaches the floor");
    }
}

void checkShells(int& failures, unsigned refinement) {
    constexpr double radius = 6371000.;
    constexpr double volume = 4 * std::numbers::pi / 3 * radius * radius * radius;
    const std::array composition{ComponentMass{0, 1e24}};
    std::array<hydrostatic::GeometryLayer, 4> layers;
    layers.fill({composition, volume / 4, 0});
    const auto geometry = hydrostatic::buildHydrostaticGeometry(layers, refinement, radius).value();
    const auto view = makeMatterView(geometry.points, 1, geometry.layout).value();
    const auto reference = measureSurfaceReference(view).value();
    const auto label = std::format("four S06 shells, {} points", geometry.points.size());
    requireSimulationNear(failures, (label + ", equal-volume radius").c_str(), reference.radiusMeters, radius, 1e-7,
                          "m");
    requireSimulationNear(failures, (label + ", center offset").c_str(),
                          computeVectorLength(reference.centerOfMassMeters), 0, 1e-7, "m");
    const auto faceCount = geometry.points.size() / 10;
    const auto outer = geometry.points.size() - 3 * faceCount + 2;
    const auto& corners = geometry.points[outer].extent.cornersMeters;
    const auto center = scaleVector(addVectors(addVectors(corners[1], corners[2]), corners[3]), 1. / 3);
    const auto edge = scaleVector(addVectors(corners[1], corners[2]), 0.5);
    for (auto site : {center, edge, corners[1]}) {
        const auto ray = readSurfaceRay(view, scaleVector(site, 2), scaleVector(site, -1)).value();
        requireSimulationCondition(failures,
                                   ray.fields == reference.fields && ray.crossings.size() == 2 &&
                                       ray.crossings.front().entering && !ray.crossings.back().entering,
                                   "no internal surfaces through shell center, at a face, edge or vertex");
        const auto& entry = ray.crossings.at(0);
        requireSimulationNear(failures, (label + ", surface pick error").c_str(),
                              computeVectorLength(subtractVectors(entry.positionMeters, site)), 0, 1e-7, "m");
        requireSimulationNear(failures, (label + ", opposite exit error").c_str(),
                              computeVectorLength(addVectors(ray.crossings.at(1).positionMeters, site)), 0, 1e-7, "m");
        if (site == center) {
            requireSimulationCondition(failures,
                                       entry.point == outer && signedHeightMeters(reference, entry.positionMeters) < 0,
                                       "negative face-center height comes from the exposed S06 tetrahedron");
        }
        if (site == corners[1]) {
            requireSimulationCondition(failures, signedHeightMeters(reference, entry.positionMeters) > 0,
                                       "unclipped positive height at the S06 vertex");
        }
    }
    const auto centerDepth = readRadialDepth(view, reference, reference.centerOfMassMeters, center).value();
    requireSimulationNear(failures, (label + ", depth along chosen center ray").c_str(), centerDepth.value(),
                          computeVectorLength(center), 1e-7, "m");
    requireSimulationCondition(failures, !readRadialDepth(view, reference, reference.centerOfMassMeters),
                               "no implicit direction at mass center");
}
} // namespace

int runSurfaceProjectionTests() {
    int failures = 0;
    checkBasin(failures);
    for (unsigned refinement : {0, 1, 2}) {
        checkShells(failures, refinement);
    }
    return failures;
}
} // namespace derivean::simulation::test
