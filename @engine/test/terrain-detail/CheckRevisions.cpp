#include "TerrainControls.hpp"
#include "terrain-revision/fn/PlanCoverage.hpp"

namespace derivean::engine::test::terrainChecks {
namespace {
void compareCold(const Coverage& incremental) {
    const auto cold = checked(terrainDetail::buildCoverage(incremental.source));
    require(cold.regions.size() == incremental.regions.size() && cold.triangleCount == incremental.triangleCount,
            "changed coverage differs from a cold build");
    for (std::size_t index = 0; index < cold.regions.size(); ++index) {
        const auto& fresh = *cold.regions[index];
        const auto& updated = *incremental.regions[index];
        require(fresh.identifier == updated.identifier && fresh.triangles == updated.triangles,
                std::format("stale geometry or binding in region {}", index));
    }
}
} // namespace

void checkRevisions() {
    ControlPoints bodies;
    addBox(bodies, {-1, 0, 0}, {0, 1, 1});
    addBox(bodies, {4, 0, 0}, {5, 1, 1});
    addBox(bodies, {8, 0, 0}, {9, 1, 1});
    addBox(bodies, {0, 0, 0}, {1, 1, 1});
    const auto first = checked(terrainDetail::buildCoverage(makeSource(bodies, 1)));
    require(first.triangleCount == 44 && first.regions.size() == 4, "initial contact seam not removed");
    for (auto& point : std::span(bodies).last(6)) {
        for (auto& corner : point.extent.cornersMeters) {
            corner.coordinateX += 3;
        }
    }
    const auto source = makeSource(bodies, 2);
    const auto plan = checked(terrainDetail::planCoverage(*source.matter, &first, {}));
    require(plan.rebuild.size() == 18, "local movement must invalidate both contacts but spare the distant box");
    const auto shifted = checked(terrainDetail::buildCoverage(source, &first));
    compareCold(shifted);
    require(shifted.reusedRegionCount == 1 && shifted.regions.back() == first.regions.back(),
            "unchanged region lost after a local change");
    const auto repeated = checked(terrainDetail::buildCoverage(source, &shifted));
    require(repeated.regions == shifted.regions && repeated.reusedRegionCount == 4, "motion during pause");

    const auto hot = checked(terrainDetail::buildCoverage(makeSource(bodies, 3, 2400), &shifted));
    require(hot.reusedRegionCount == 0, "temperature change reused stale emission");
    for (std::size_t index = 0; index < hot.regions.size(); ++index) {
        const auto& region = *hot.regions[index];
        require(region.revision.geometry == shifted.regions[index]->revision.geometry && region.revision.thermal == 3 &&
                    region.triangles == shifted.regions[index]->triangles,
                "thermal refresh changed geometry or missed temperature");
    }
    std::ranges::reverse(bodies);
    const auto reordered = checked(terrainDetail::buildCoverage(makeSource(bodies, 4), &hot));
    compareCold(reordered);
    bodies.resize(18);
    const auto removed = checked(terrainDetail::buildCoverage(makeSource(bodies, 5), &reordered));
    compareCold(removed);
    ControlPoints block;
    addBox(block, {0, 0, 0}, {1, 1, 1});
    const auto fixed = checked(terrainDetail::buildCoverage(makeSource(block, 6)));
    for (auto& point : block) {
        for (auto& vertex : point.extent.cornersMeters) {
            vertex.coordinateZ += 0.125;
        }
    }
    const auto lifted = checked(terrainDetail::buildCoverage(makeSource(block, 7), &fixed));
    require(lifted.regions.front()->revision == terrainDetail::RegionRevision{7, 6, 6},
            "motion with preserved S04 inputs changed material or thermal identity");
    auto restored = removed.source;
    ++restored.revision.runIdentity;
    require(checked(terrainDetail::buildCoverage(restored, &removed)).reusedRegionCount == 0, "reused a previous run");
    restored.material = first.source.material;
    require(!terrainDetail::buildCoverage(restored), "accepted unrelated S04 source");
    std::stop_source cancellation;
    cancellation.request_stop();
    require(!terrainDetail::buildCoverage(source, &shifted, cancellation.get_token()), "cancelled build succeeded");
}
} // namespace derivean::engine::test::terrainChecks
