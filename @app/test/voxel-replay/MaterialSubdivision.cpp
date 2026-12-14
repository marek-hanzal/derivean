#include "MaterialSubdivision.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include <array>

namespace derivean::engine::test::voxelReplay {
void checkMaterialSubdivision() {
    using namespace simulation::thermodynamics;
    using voxelGrid::ExposedContribution;
    constexpr double faceAreaSquareMeters = voxelGrid::VoxelEdgeMeters * voxelGrid::VoxelEdgeMeters;
    ThermodynamicState cool{};
    cool.purpose = EvaluationPurpose::occupiedVolume;
    cool.temperatureKelvin = 2200;
    cool.volumeCubicMeters = 1;
    cool.components = {{ironComponent, 1, 0, 1, 0, 0}};
    auto hot = cool;
    hot.temperatureKelvin = 2800;
    hot.components = {{ironComponent, 0.375, 0.375, 0.375, 0.375, 0}, {forsteriteComponent, 0, 0.25, 0, 0.25, 0}};

    // The hot state contributes 9/16 of a face's iron area and the cool state 1/2.
    // Halving the hot patch preserves its total area but each part has a smaller share than the cool patch.
    const std::array original{ExposedContribution{0, 0.5 * faceAreaSquareMeters},
                              ExposedContribution{1, 0.75 * faceAreaSquareMeters}};
    const std::array divided{ExposedContribution{0, 0.375 * faceAreaSquareMeters},
                             ExposedContribution{2, 0.375 * faceAreaSquareMeters},
                             ExposedContribution{1, 0.5 * faceAreaSquareMeters}};
    const auto before = render::selectVoxelMaterial(original, std::array{cool, hot});
    const auto after = render::selectVoxelMaterial(divided, std::array{hot, cool, hot});
    require(before && *before && after && *after, "a voxel lost its exposed S04 material");
    require((*before)->component == ironComponent && (*after)->component == ironComponent &&
                (*before)->temperatureKelvin == hot.temperatureKelvin &&
                (*after)->temperatureKelvin == hot.temperatureKelvin && (*before)->liquidVolumeFraction == 0.5 &&
                (*after)->liquidVolumeFraction == 0.5,
            std::format("expected both iron appearances at 2800 K and liquid volume fraction 0.5, got {} and {} K",
                        (*before)->temperatureKelvin, (*after)->temperatureKelvin));
}
} // namespace derivean::engine::test::voxelReplay
