#include "sky/fn/ProjectStar.hpp"
#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "matter-section/fn/SectionClipping.hpp"
#include "section/fn/ThermalBoundary.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
#include <numbers>

namespace derivean::render {
namespace {
using engine::planetaryLight::PlanetaryLight;
using engine::planetView::Camera;
using world::Vector3Double;

// Ray at normalized clip (x,y) is -towardCamera + right*x*width/depth + up*y*height/depth.
// A half-space through the eye becomes a half-plane even for silhouettes crossing the eye plane.
world::SectionInequality projectPlane(const Camera& camera, Vector3Double inward) {
    return {-world::computeDotProduct(inward, camera.towardCamera),
            world::computeDotProduct(inward, camera.right) * camera.widthMeters / camera.depthMeters,
            world::computeDotProduct(inward, camera.up) * camera.heightMeters / camera.depthMeters, 0};
}

std::expected<world::SectionPolygon, std::string> projectDisc(const Camera& camera, const PlanetaryLight& light) {
    const auto direction = light.towardStar;
    const double sine = simulation::astronomy::nominalSolarRadiusMeters / light.distanceMeters;
    if (!(sine > 0 && sine < 1) || !(std::abs(world::computeVectorLengthSquared(direction) - 1) < 1e-12)) {
        return std::unexpected("A stellar disc needs a unit direction and a distance beyond the photosphere");
    }
    const double depth = -world::computeDotProduct(direction, camera.towardCamera);
    const double horizontal = std::abs(world::computeDotProduct(direction, camera.right));
    const double vertical = std::abs(world::computeDotProduct(direction, camera.up));
    const auto outside = [&](double offset, double span) {
        const double slope = span / camera.depthMeters;
        return offset - depth * slope > sine * std::hypot(1., slope);
    };
    if (depth <= -sine || outside(horizontal, camera.widthMeters) || outside(vertical, camera.heightMeters)) {
        return world::SectionPolygon{};
    }
    const auto reference = horizontal < 0.75 ? camera.right : camera.up;
    const auto first = world::normalizeVector(world::computeCrossProduct(direction, reference));
    const auto second = world::computeCrossProduct(direction, first);
    const double cosine = std::sqrt(1 - sine * sine);
    // Circumscribed cone, relative angular radius excess below 0.031% at 128 edges.
    constexpr int segments = 128;
    world::SectionPolygon disc{{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
    for (int step = 0; step < segments && !disc.empty(); ++step) {
        const double angle = 2 * std::numbers::pi * step / segments;
        const auto tangent =
            world::addVectors(world::scaleVector(first, std::cos(angle)), world::scaleVector(second, std::sin(angle)));
        const auto inward =
            world::subtractVectors(world::scaleVector(direction, sine), world::scaleVector(tangent, cosine));
        disc = world::clipSectionPolygon(disc, projectPlane(camera, inward));
    }
    return disc;
}

void appendDisc(OpaqueSurface& surface, const world::SectionPolygon& polygon) {
    // At nominal irradiance the unresolved white photosphere saturates all three display channels.
    const auto vertex = [](world::SectionCoordinate point) {
        return OpaqueVertex{{static_cast<float>(point.horizontal), static_cast<float>(point.vertical), 1},
                            {1, 1, 1, 1}};
    };
    for (std::size_t corner = 2; corner < polygon.size(); ++corner) {
        surface.triangles.insert(surface.triangles.end(),
                                 {vertex(polygon.front()), vertex(polygon[corner - 1]), vertex(polygon[corner])});
    }
}

void subtractHorizon(OpaqueSurface& surface, const Camera& camera, world::SectionPolygon disc,
                     const ThermalBoundary& boundary) {
    const auto eye =
        world::addVectors(camera.centerMeters, world::scaleVector(camera.towardCamera, camera.depthMeters / 2));
    std::vector<world::SectionPatch> visible, outside, hidden;
    visible.push_back({0, std::move(disc), 0});
    for (const auto& face : boundary.triangles) {
        const auto& corners = face.cornersMeters;
        const auto first = world::subtractVectors(corners[0], eye);
        const auto second = world::subtractVectors(corners[1], eye);
        const auto third = world::subtractVectors(corners[2], eye);
        const auto normal = world::computeCrossProduct(first, second);
        const double determinant = world::computeDotProduct(normal, third);
        if (determinant == 0) {
            continue;
        }
        // Positive combinations of the three eye-to-vertex vectors are precisely the rays through the face.
        const auto edge = [&](Vector3Double axis) {
            return projectPlane(camera, determinant < 0 ? world::scaleVector(axis, -1) : axis);
        };
        const std::array edges{edge(normal), edge(world::computeCrossProduct(second, third)),
                               edge(world::computeCrossProduct(third, first))};
        outside.clear();
        hidden.clear();
        for (auto& patch : visible) {
            world::splitSectionPatch(outside, hidden, patch, 1, edges);
        }
        if (outside.empty()) {
            return;
        }
        visible.swap(outside);
    }
    for (const auto& piece : visible) {
        appendDisc(surface, piece.polygon);
    }
}
} // namespace

std::expected<void, std::string> appendStar(OpaqueSurface& surface, const Camera& camera, const PlanetaryLight& light) {
    auto disc = projectDisc(camera, light);
    if (!disc) {
        return std::unexpected(disc.error());
    }
    appendDisc(surface, *disc);
    return {};
}

std::expected<OpaqueSurface, std::string> projectLocalSky(SDL_Rect viewport,
                                                          const engine::voxelView::Projection& projection,
                                                          const PlanetaryLight& light,
                                                          const std::shared_ptr<const world::MaterialFields>& fields,
                                                          ThermalBoundary& boundary) {
    if (!fields) {
        return std::unexpected("Local sky needs the displayed terrain inventory");
    }
    const Camera camera{world::addVectors(projection.originMeters, projection.centerRelativeMeters),
                        projection.towardCamera,
                        projection.right,
                        projection.up,
                        projection.widthMeters,
                        projection.heightMeters,
                        projection.depthMeters};
    auto disc = projectDisc(camera, light);
    if (!disc) {
        return std::unexpected(disc.error());
    }
    OpaqueSurface surface{viewport, {}};
    if (!disc->empty()) {
        if (boundary.fields != fields) {
            boundary = thermalBoundary(fields);
        }
        subtractHorizon(surface, camera, std::move(*disc), boundary);
    }
    return surface;
}
} // namespace derivean::render
