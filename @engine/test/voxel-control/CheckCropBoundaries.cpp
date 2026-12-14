#include "CheckVoxelControls.hpp"
#include "ControlMatter.hpp"
#include "local-matter/fn/ReadLocalMatter.hpp"
#include "planet-run/RunExpectations.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <bit>
#include <tuple>

namespace derivean::engine::test::voxelControl {
namespace {
using namespace voxelGrid;
using planetChecks::checked;
using world::MaterialVolume;
using world::Vector3Double;

world::MatterView commitSeamMatter(const MaterialVolume& extent) {
    constexpr world::SpatialLayout layout{{{-8, -8, -8}, {20, 20, 8}}, 8, 200};
    const auto point = uniformMatter(extent, 0);
    world::MatterView matter;
    planetChecks::accept(simulation::commitMatter(matter, std::span{&point, 1}, layout));
    return matter;
}

void checkShallowExposure() {
    constexpr double boundary = 1.125;
    const double upper = std::nextafter(boundary, 2.0);
    const MaterialVolume extent{{Vector3Double{-2, 0, upper}, {1, 0, boundary}, {-2, 2, upper}, {0.25, -1, 1.5}}};
    const auto matter = commit({uniformMatter(extent, 0)});
    const auto region = checked(world::prepareLocalMatter(matter, {{0, 0, 0}, {2, 2, 2}}));
    const auto exposedArea = [&](double lowerHeight, double upperHeight) {
        const auto exposure =
            checked(world::readLocalExposure(region, {{0, 0, lowerHeight}, {0.125, 0.125, upperHeight}}));
        double area = 0;
        for (const auto& contribution : exposure) {
            area += contribution.areaSquareMeters;
        }
        return area;
    };
    // At every X in the square, the base lies above 1.125 m by (1 - X) / 3 times one binary64 spacing.
    compare(exposedArea(1, boundary), 0, "shallow face strictly above the voxel [m²]");
    compare(exposedArea(boundary, upper), 1.0 / 64, "shallow face inside the adjacent slab [m²]", 1e-14);
}

void checkSeamOccupancy() {
    constexpr VoxelBox left{{0, 0, 0}, {16, 16, 16}}, right{{16, 0, 0}, {32, 16, 16}};
    constexpr VoxelBox combined{{0, 0, 0}, {32, 16, 16}};
    constexpr VoxelIndex seam{16, 4, 4}, neighbour{15, 4, 4};
    // Retain the exact binary64 vertices of the occupied and empty seam controls near half a voxel.
    constexpr std::array controls{std::pair{MaterialVolume{{Vector3Double{0, 0, 0x1.8b88ce703afbp-1},
                                                            {5, 0, 0x1.158fc504816dp-3},
                                                            {0, 8, 0x1.85c467381d7d8p+0},
                                                            {1.5, 0.5, -5}}},
                                            true},
                                  std::pair{MaterialVolume{{Vector3Double{0, 0, 0x1.c867381d7dbecp-1},
                                                            {5, 0, -0x1.40ebedfa441p-6},
                                                            {0, 9, 0x1.a4339c0ebedf6p+0},
                                                            {1.5, 0.5, -5}}},
                                            false}};
    for (const auto& [extent, expectedOccupied] : controls) {
        const auto matter = commitSeamMatter(extent);
        const auto complete = checked(buildGeometry(matter, combined));
        const auto leftGeometry = checked(buildGeometry(matter, left));
        const auto rightGeometry = checked(buildGeometry(matter, right));
        for (const auto& [name, first, second] :
             {std::tuple{"combined", complete, complete}, std::tuple{"split", leftGeometry, rightGeometry}}) {
            const auto* leftVoxel = findVoxel(*first, neighbour);
            const auto* seamVoxel = findVoxel(*second, seam);
            require(leftVoxel, std::format("{} seam lost the left voxel (15, 4, 4)", name));
            const bool outwardWall = hasFace(*leftVoxel, VoxelFace::positiveX);
            require((seamVoxel != nullptr) == expectedOccupied && outwardWall == !expectedOccupied &&
                        (!seamVoxel || !hasFace(*seamVoxel, VoxelFace::negativeX)),
                    std::format("{} seam at (16, 4, 4): expected occupied {}, got {}; left +X wall {}", name,
                                expectedOccupied, seamVoxel != nullptr, outwardWall));
        }
    }
}

void checkSeamExposure() {
    constexpr MaterialVolume extent{{Vector3Double{0, 0, 0x1.2b09a02752532p+0},
                                     {5, 0, -0x1.b627525460af8p-2},
                                     {0, 8, 0x1.eb09a02752532p+0},
                                     {1.5, 0.5, -5}}};
    constexpr world::SpaceBox voxel{{2, 0.5, 0.5}, {2.125, 0.625, 0.625}};
    const auto matter = commitSeamMatter(extent);
    const auto area = [&](world::SpaceBox halo) {
        const auto exposure =
            checked(world::readLocalExposure(checked(world::prepareLocalMatter(matter, halo)), voxel));
        require(exposure.size() == 1 && exposure.front().point == 0 && exposure.front().areaSquareMeters > 0,
                "the seam voxel must expose the same S01 point from both regions");
        return exposure.front().areaSquareMeters;
    };
    const double haloArea = area({{-0.125, -0.125, -0.125}, {2.125, 2.125, 2.125}});
    const double ownerArea = area({{1.875, -0.125, -0.125}, {4.125, 2.125, 2.125}});
    require(
        std::bit_cast<std::uint64_t>(haloArea) == std::bit_cast<std::uint64_t>(ownerArea),
        std::format("seam exposure at (16, 4, 4) differs by region: halo {:a} m², owner {:a} m²", haloArea, ownerArea));
}
} // namespace

void checkCropBoundaries() {
    checkShallowExposure();
    checkSeamExposure();
    checkSeamOccupancy();
}
} // namespace derivean::engine::test::voxelControl
