#include "CheckVoxelControls.hpp"
#include "ControlMatter.hpp"
#include "planet-run/RunExpectations.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"

namespace derivean::engine::test::voxelControl {
namespace {
using namespace voxelGrid;
using enum VoxelFace;
using planetChecks::checked;
using simulation::test::componentArea;

void checkCube(const Geometry& geometry, std::int64_t left) {
    require(geometry.voxels.size() == 512, "a solid metre cube must occupy 8 × 8 × 8 native voxels");
    for (std::int64_t column = left; column < left + 8; ++column) {
        for (std::int64_t row = 0; row < 8; ++row) {
            for (std::int64_t layer = 0; layer < 8; ++layer) {
                const VoxelIndex index{column, row, layer};
                const auto description = std::format("cube voxel ({}, {}, {})", column, row, layer);
                const auto* voxel = findVoxel(geometry, index);
                require(voxel && voxel->index == index, description + " is missing");
                require(voxelCornerMeters(index) == world::Vector3Double{column / 8.0, row / 8.0, layer / 8.0},
                        description + " has an incorrect planet corner");
                const std::array expected{std::pair{negativeX, column == 8}, std::pair{positiveX, column == 23},
                                          std::pair{negativeY, row == 0},    std::pair{positiveY, row == 7},
                                          std::pair{negativeZ, layer == 0},  std::pair{positiveZ, layer == 7}};
                for (const auto& [face, exposed] : expected) {
                    require(hasFace(*voxel, face) == exposed,
                            std::format("{} face {} has incorrect exposure (including the region seam)", description,
                                        static_cast<int>(face)));
                }
            }
        }
    }
}

void checkBand(const world::SectionReading& reading) {
    compare(componentArea(reading, 1), 0.1, "two-metre B band [m²]", 1e-13);
    for (const double horizontal : {0.0, 0.5, 1.0, 1.5, 2.0}) {
        // Intersect every B patch with the vertical test line, then check the union of intervals.
        std::vector<std::pair<double, double>> intervals;
        for (const auto& patch : reading.patches) {
            if (world::pointComponents(*reading.fields, patch.point).front().component != 1) {
                continue;
            }
            double bottom = 1;
            double top = 0;
            for (std::size_t corner = 0; corner < patch.polygon.size(); ++corner) {
                const auto first = world::sectionPosition(reading.plane, patch.polygon[corner]);
                const auto second =
                    world::sectionPosition(reading.plane, patch.polygon[(corner + 1) % patch.polygon.size()]);
                const double position = horizontal + 1;
                if (std::abs(first.coordinateX - position) < 1e-13) {
                    bottom = std::min(bottom, first.coordinateZ);
                    top = std::max(top, first.coordinateZ);
                }
                if (std::min(first.coordinateX, second.coordinateX) < position &&
                    position < std::max(first.coordinateX, second.coordinateX)) {
                    const double fraction = (position - first.coordinateX) / (second.coordinateX - first.coordinateX);
                    const double height = std::lerp(first.coordinateZ, second.coordinateZ, fraction);
                    bottom = std::min(bottom, height);
                    top = std::max(top, height);
                }
            }
            if (bottom < top) {
                intervals.emplace_back(bottom, top);
            }
        }
        std::ranges::sort(intervals);
        double coveredThrough = 0.10 + horizontal / 4;
        const auto description = std::format("B band at x = {} m", horizontal + 1);
        require(!intervals.empty(), description + " is empty");
        compare(intervals.front().first, coveredThrough, description + " lower edge [m]", 1e-13);
        for (const auto& [bottom, top] : intervals) {
            require(bottom <= coveredThrough + 1e-13, description + " contains a gap");
            coveredThrough = std::max(coveredThrough, top);
        }
        compare(coveredThrough, 0.15 + horizontal / 4, description + " upper edge [m]", 1e-13);
    }
}

std::array<double, 2> exposedAreas(const Geometry& geometry, const Voxel& voxel) {
    std::array<double, 2> areas{};
    for (const auto& part : exposedContributions(geometry, voxel)) {
        const auto component = world::pointComponents(*geometry.matter->fields, part.point).front().component;
        areas.at(component) += part.areaSquareMeters;
    }
    return areas;
}

void checkMixture(bool equalAreas) {
    auto points = textureMixture(equalAreas);
    const auto original = commit(points);
    std::ranges::reverse(points);
    const auto reversed = commit(points);
    const std::array sources{original, reversed};
    const std::array<VoxelBox, 2> boxes{VoxelBox{{0, 0, 0}, {1, 1, 1}}, VoxelBox{{1, 0, 0}, {2, 1, 1}}};
    constexpr double faceArea = 1.0 / 64;
    const double split = equalAreas ? 0.5 : 0.875;
    const std::array expected{std::array{(4 - 3 * split) * faceArea, (1 + 3 * split) * faceArea},
                              std::array{5 * faceArea, 0.0}};
    for (const std::size_t threadCount : {1, 2}) {
        std::array<std::array<double, 2>, 4> measured;
        WorkQueue workers(threadCount);
        workers.runBatch(measured.size(), [&](std::size_t index) {
            const auto body = index % boxes.size();
            const auto geometry = checked(buildGeometry(sources.at(index / boxes.size()), boxes.at(body)));
            const auto* voxel = findVoxel(*geometry, boxes.at(body).lower);
            require(voxel && hasFace(*voxel, positiveZ) && hasFace(*voxel, negativeY), "missing texture control faces");
            require(!hasFace(*voxel, body == 0 ? positiveX : negativeX), "texture control has a false shared wall");
            measured.at(index) = exposedAreas(*geometry, *voxel);
        });
        for (std::size_t index = 0; index < measured.size(); ++index) {
            for (std::size_t component = 0; component < 2; ++component) {
                compare(measured.at(index).at(component), expected.at(index % boxes.size()).at(component),
                        std::format("voxel {}, source order {}, threads {}, equal areas {}, component {} [m²]",
                                    index % boxes.size(), index / boxes.size(), threadCount, equalAreas, component),
                        1e-14);
            }
        }
    }
}

} // namespace

void checkDisconnectedPlate() {
    ControlPoints points;
    const auto appendBox = [&](world::SpaceBox box, std::uint32_t component) {
        simulation::test::appendLayer(
            points, 0, 1,
            [](double) {
                return 0.;
            },
            [](double) {
                return 1.;
            },
            [&](world::MaterialVolume extent) {
                for (auto& corner : extent.cornersMeters) {
                    corner = {std::lerp(box.lowerMeters.coordinateX, box.upperMeters.coordinateX, corner.coordinateX),
                              std::lerp(box.lowerMeters.coordinateY, box.upperMeters.coordinateY, corner.coordinateY),
                              std::lerp(box.lowerMeters.coordinateZ, box.upperMeters.coordinateZ, corner.coordinateZ)};
                }
                return uniformMatter(extent, component);
            });
    };
    appendBox({{-0.125, -0.125, -0.125}, {0.135, 0.25, 0.25}}, 0);
    appendBox({{0.15, 0, 0}, {0.16, 0.125, 0.125}}, 1);
    const auto matter = commit(std::move(points));
    const auto plate = checked(world::readPosition(matter, {0.155, 0.0625, 0.0625}));
    require(plate.material && world::pointComponents(*plate.fields, plate.material->point).front().component == 1,
            "the discarded neighbouring cell must still contain the physical B plate");
    const auto geometry = checked(buildGeometry(matter, {{0, 0, 0}, {2, 1, 1}}));
    const auto* voxel = findVoxel(*geometry, {});
    require(voxel && voxel->exposedFaces == static_cast<std::uint8_t>(positiveX) && !findVoxel(*geometry, {1, 0, 0}),
            "the solid A cube should expose +X next to the discarded cell holding the A cap and separate B plate");
    const auto areas = exposedAreas(*geometry, *voxel);
    constexpr double faceArea = 1.0 / 64;
    compare(areas.at(0), faceArea, "connected A cap exposure [m²]", 1e-14);
    compare(areas.at(1), 0, "disconnected B plate exposure accidentally assigned to A [m²]", 1e-14);
}

void checkLayers() {
    const auto matter = commit(inclinedLayer(), {1, 0, 0});
    const world::SectionPlane middle{{1, 0.5, 0}, {2, 0, 0}, {0, 0, 1}, false};
    const auto beforeSection = checked(world::readSection(matter, middle));
    checkBand(beforeSection);
    const world::SpaceBox firstVoxel{{1, 0, 0}, {1.125, 0.125, 0.125}};
    const auto beforeVolume = checked(world::readVolume(matter, firstVoxel));
    compare(beforeVolume.components.at(0).kilograms, 1.796875, "first voxel A [kg]", 1e-13);
    compare(beforeVolume.components.at(1).kilograms, 0.15625, "first voxel B [kg]", 1e-13);
    for (const auto left : {8, 16}) {
        const double leftMeters = left / 8.0;
        const auto front = checked(world::readSection(matter, {{leftMeters, 0, 0}, {1, 0, 0}, {0, 0, 1}, false}));
        const auto top = checked(world::readSection(matter, {{leftMeters, 0, 1}, {1, 0, 0}, {0, 1, 0}, false}));
        compare(componentArea(front, 0), 0.95, "front A [m²]", 1e-13);
        compare(componentArea(front, 1), 0.05, "front B [m²]", 1e-13);
        compare(componentArea(top, 0), 1, "top A [m²]", 1e-13);
        compare(componentArea(top, 1), 0, "top B [m²]", 1e-13);
        const auto geometry = checked(buildGeometry(matter, {{left, 0, 0}, {left + 8, 8, 8}}));
        checkCube(*geometry, left);
        require(geometry->matter == matter, "native voxels must retain their exact committed matter");
    }
    const auto afterSection = checked(world::readSection(matter, middle));
    const auto afterVolume = checked(world::readVolume(matter, firstVoxel));
    require(afterSection.fields == beforeSection.fields && afterSection.patches == beforeSection.patches &&
                afterVolume.fields == beforeVolume.fields && afterVolume.components == beforeVolume.components &&
                afterVolume.occupiedCubicMeters == beforeVolume.occupiedCubicMeters &&
                afterVolume.internalEnergyJoules == beforeVolume.internalEnergyJoules &&
                afterVolume.momentumKilogramMetersPerSecond == beforeVolume.momentumKilogramMetersPerSecond,
            "S01 section or volume changed after native projection");
    checkMixture(false);
    checkMixture(true);
}
} // namespace derivean::engine::test::voxelControl
