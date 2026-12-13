#include "matter-section/fn/SectionPassages.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/SectionClipping.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::world {
namespace {
// Project both triangles onto the section along the chosen axis. This
// also permits a partial face where a neighbouring volume has been split.
void projectedEdges(SectionPassage& passage, std::size_t start, const FaceCorners& face, const SectionPlane& plane,
                    Vector3Double movement) {
    for (std::size_t index = 0; index < 3; ++index) {
        passage.boundaries[start + index] = projectedEdge(face, index, plane.originMeters, plane.horizontalSpanMeters,
                                                          plane.verticalSpanMeters, movement);
    }
}

std::vector<SectionPassage> findPassages(const MatterSnapshot& snapshot, const SectionPlane& plane,
                                         std::uint32_t point) {
    const auto normal = orientedAreaVector(plane.horizontalSpanMeters, plane.verticalSpanMeters);
    const auto movement = sectionDirection(normal, plane.positiveNormalSide);
    std::vector<SectionPassage> passages;
    for (const auto& boundary : volumePlanes(snapshot.fields->extents[point])) {
        // Follow a ray from the interface back to the original cut. An exit
        // has positive inward derivative along the requested direction and
        // a negative inward value at the cut.
        if (computeDotProduct(boundary.inward, movement) <= 0) {
            continue;
        }
        const auto side = preciseSectionInequality(boundary, plane.originMeters, plane.horizontalSpanMeters,
                                                   plane.verticalSpanMeters, movement);
        if (side.changePerMeter <= 0 ||
            side.offset + std::min(side.horizontal, 0.) + std::min(side.vertical, 0.) >= 0) {
            continue;
        }
        SectionPassage passage{};
        passage.boundaries[0] = {-side.offset, -side.horizontal, -side.vertical, 0};
        const auto& face = boundary.cornersMeters;
        projectedEdges(passage, 1, face, plane, movement);
        const auto bounds = closedFaceBounds(face, snapshot.layout.coverage);
        for (auto neighbor : candidates(snapshot, bounds)) {
            if (point == neighbor) {
                continue;
            }
            const auto other = coplanarFace(face, snapshot.fields->extents[neighbor]);
            if (!other) {
                continue;
            }
            projectedEdges(passage, 4, *other, plane, movement);
            if (sectionPolygonArea(sectionFootprint(passage.boundaries)) > 0) {
                passage.neighbor = neighbor;
                passages.push_back(passage);
            }
        }
    }
    return passages;
}
} // namespace

void retainConnectedPatches(SectionReading& reading, double area, std::vector<SectionPatch>& patches,
                            std::uint32_t opposite, const MatterSnapshot& snapshot, SectionPassages& passages) {
    std::vector<SectionPatch> connected;
    using Path = std::vector<std::uint32_t>;
    std::vector<std::pair<SectionPatch, Path>> pending;
    for (auto& patch : patches) {
        if (patch.point == opposite) {
            connected.push_back(std::move(patch));
        } else {
            pending.emplace_back(std::move(patch), Path{opposite});
        }
    }
    while (!pending.empty()) {
        auto [patch, path] = std::move(pending.back());
        pending.pop_back();
        const auto point = path.back();
        auto [entry, inserted] = passages.try_emplace(point);
        if (inserted) {
            entry->second = findPassages(snapshot, reading.plane, point);
        }
        std::vector<SectionPatch> remaining;
        remaining.push_back(std::move(patch));
        for (const auto& passage : entry->second) {
            // A straight ray cannot enter a convex volume twice. Exclude
            // cyclic paths even for rounding residuals on a shared edge.
            if (std::ranges::find(path, passage.neighbor) != path.end()) {
                continue;
            }
            std::vector<SectionPatch> outside, inside;
            for (auto& part : remaining) {
                splitSectionPatch(outside, inside, part, area, passage.boundaries);
            }
            remaining.swap(outside);
            for (auto& part : inside) {
                if (part.point == passage.neighbor) {
                    connected.push_back(std::move(part));
                } else {
                    pending.emplace_back(std::move(part), path);
                    pending.back().second.push_back(passage.neighbor);
                }
            }
            if (remaining.empty()) {
                break;
            }
        }
        // Uncovered exit area is a real break in the material. Keep the
        // original reading on the far side of that break.
        for (auto& part : remaining) {
            reading.patches.push_back(std::move(part));
        }
    }
    patches.swap(connected);
}
} // namespace derivean::world
