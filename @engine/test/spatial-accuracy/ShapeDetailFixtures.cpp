#include "ShapeDetail.hpp"

#include "hydrostatic-geometry/fn/ShellSurface.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/ControlVolumes.hpp"
#include "matter/fn/CommitMatter.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <format>
#include <span>
#include <stdexcept>
#include <string_view>

namespace derivean::engine::test::spatialAccuracy {
namespace {
world::MatterView commitShape(std::span<const world::MaterialPointInput> points, world::SpatialLayout layout,
                              std::string_view description) {
    world::MatterView view;
    if (const auto committed = simulation::commitMatter(view, points, layout); !committed) {
        throw std::runtime_error(std::format("{} S01 commit: {}", description, committed.error()));
    }
    return view;
}

world::MatterView commitTranslatedShape(simulation::test::ControlPoints points, world::Vector3Double translationMeters,
                                        double cellWidthMeters, std::string_view description) {
    auto layout = simulation::test::controlLayout;
    layout.coverage = world::planetBox(layout.coverage, translationMeters);
    layout.cellWidthMeters = cellWidthMeters;
    for (auto& point : points) {
        for (auto& positionMeters : point.extent.cornersMeters) {
            positionMeters = world::addVectors(positionMeters, translationMeters);
        }
    }
    return commitShape(points, layout, description);
}
} // namespace

world::MatterView makeShapeDetailSphere() {
    constexpr unsigned refinements = 3;
    const auto faces = simulation::hydrostatic::unitShellSurface(refinements);
    simulation::test::ControlPoints points;
    points.reserve(faces.size());
    for (const auto& face : faces) {
        const world::MaterialVolume extent{{world::Vector3Double{}, face[0], face[1], face[2]}};
        // One kilogram per cubic metre of represented support, with no equal-volume scaling of the shell.
        points.push_back({extent, {{1, world::materialVolumeCubicMeters(extent)}}, 0, {}});
    }
    constexpr world::SpatialLayout layout{{{-1.25, -1.25, -1.25}, {1.25, 1.25, 1.25}}, 0.5, 50000};
    return commitShape(points, layout, "faceted unit sphere");
}

world::MatterView makeShapeDetailThinLayer(world::Vector3Double translationMeters, double cellWidthMeters) {
    return commitTranslatedShape(simulation::test::inclinedLayer(), translationMeters, cellWidthMeters, "thin layer");
}

world::MatterView makeShapeDetailGap(world::Vector3Double translationMeters, double cellWidthMeters) {
    return commitTranslatedShape(simulation::test::separatedLayers(), translationMeters, cellWidthMeters, "layer gap");
}
} // namespace derivean::engine::test::spatialAccuracy
