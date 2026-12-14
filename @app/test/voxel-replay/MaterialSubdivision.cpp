#include "MaterialSubdivision.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include <array>
#include <cmath>

namespace derivean::engine::test::voxelReplay {
namespace {
using namespace simulation::thermodynamics;

void checkRecoveredSubdivision() {
    using voxelGrid::ExposedContribution;
    constexpr double faceAreaSquareMeters = voxelGrid::VoxelEdgeMeters * voxelGrid::VoxelEdgeMeters;
    constexpr double pressurePascals = 10e9;
    const std::array laws{ironLaw()};
    const auto recover = [&](double temperatureKelvin, double share) {
        const std::array unitMass{world::ComponentMass{ironComponent, 1}};
        const auto initial = evaluateAtPressureAndTemperature(unitMass, laws, pressurePascals, temperatureKelvin);
        require(initial.has_value(), initial ? "" : initial.error().reason);
        const std::array mass{world::ComponentMass{ironComponent, share}};
        const auto recovered = recoverFromVolumeAndEnergy(mass, laws, initial->volumeCubicMeters * share,
                                                          initial->internalEnergyJoules * share);
        require(recovered.has_value(), recovered ? "" : recovered.error().reason);
        return *recovered;
    };
    const auto cool = recover(2197.125, 1);
    const auto hot = recover(2997.25, 1);
    const auto first = recover(2997.25, 0.4);
    const auto second = recover(2997.25, 0.6);
    const std::array before{ExposedContribution{0, 0.5 * faceAreaSquareMeters},
                            ExposedContribution{1, 0.75 * faceAreaSquareMeters}};
    const std::array after{ExposedContribution{0, 0.4 * 0.75 * faceAreaSquareMeters},
                           ExposedContribution{1, 0.5 * faceAreaSquareMeters},
                           ExposedContribution{2, 0.6 * 0.75 * faceAreaSquareMeters}};
    const auto original = render::selectVoxelMaterial(before, std::array{cool, hot});
    const auto recovered = render::selectVoxelMaterial(after, std::array{first, cool, second});
    require(original && *original && recovered && *recovered, "independent S04 recovery has no appearance");
    require((*original)->texture == (*recovered)->texture &&
                (*original)->textureIdentifier == (*recovered)->textureIdentifier,
            std::format("recovering material at {} and {} K changed the {} K texture to {} K", first.temperatureKelvin,
                        second.temperatureKelvin, (*original)->temperatureKelvin, (*recovered)->temperatureKelvin));
}

void checkRecoveredTextureBoundary() {
    using voxelGrid::ExposedContribution;
    constexpr double faceAreaSquareMeters = voxelGrid::VoxelEdgeMeters * voxelGrid::VoxelEdgeMeters;
    constexpr double pressurePascals = 1e9;
    constexpr double boundaryTemperatureKelvin = 2450.0000225440563;
    const std::array laws{ironLaw()};
    const std::array fullMass{world::ComponentMass{ironComponent, 1}};
    const std::array halfMass{world::ComponentMass{ironComponent, 0.5}};
    const auto cool = evaluateAtPressureAndTemperature(fullMass, laws, pressurePascals, 2200);
    const auto hot = evaluateAtPressureAndTemperature(fullMass, laws, pressurePascals, boundaryTemperatureKelvin);
    require(cool.has_value() && hot.has_value(), "cannot prepare the S04 texture boundary");
    const double halfVolume = hot->volumeCubicMeters / 2;
    const double halfEnergy = hot->internalEnergyJoules / 2;
    const auto first = recoverFromVolumeAndEnergy(halfMass, laws, halfVolume, halfEnergy);
    const auto second = recoverFromVolumeAndEnergy(halfMass, laws, std::nextafter(halfVolume, 1), halfEnergy);
    require(first.has_value() && second.has_value(), "cannot recover the S04 texture boundary");

    // On macOS arm64 the roundoff in the two recoveries straddles the red channel's binary32 rounding boundary.
    const std::array patches{ExposedContribution{0, 0.375 * faceAreaSquareMeters},
                             ExposedContribution{1, 0.5 * faceAreaSquareMeters},
                             ExposedContribution{2, 0.375 * faceAreaSquareMeters}};
    const std::array single{ExposedContribution{0, faceAreaSquareMeters}};
    const auto& representative = first->temperatureKelvin <= second->temperatureKelvin ? *first : *second;
    const auto expected = render::selectVoxelMaterial(single, std::array{representative});
    const auto selected = render::selectVoxelMaterial(patches, std::array{*first, *cool, *second});
    require(expected && *expected && selected && *selected, "recovered children have no material projection");
    require((*selected)->temperatureKelvin == representative.temperatureKelvin &&
                (*selected)->texture == (*expected)->texture &&
                (*selected)->textureIdentifier == (*expected)->textureIdentifier,
            std::format("rounding between children at {:.17g} and {:.17g} K let the {:.17g} K patch win",
                        first->temperatureKelvin, second->temperatureKelvin, (*selected)->temperatureKelvin));
}

void checkFixedRepresentative() {
    using voxelGrid::ExposedContribution;
    constexpr double faceAreaSquareMeters = voxelGrid::VoxelEdgeMeters * voxelGrid::VoxelEdgeMeters;
    ThermodynamicState solid{};
    solid.purpose = EvaluationPurpose::occupiedVolume;
    solid.volumeCubicMeters = 1;
    solid.temperatureKelvin = 2048;
    solid.components = {{ironComponent, 1, 0, 1, 0, 0}};
    const double temperatureSpacing = std::nextafter(solid.temperatureKelvin, 4096) - solid.temperatureKelvin;
    auto intermediate = solid;
    intermediate.temperatureKelvin += 192 * temperatureSpacing;
    auto hotter = solid;
    hotter.temperatureKelvin += 384 * temperatureSpacing;

    // Consecutive differences are inside the display allowance. The endpoints are separated by 384 ULP.
    const std::array chain{ExposedContribution{1, 0.25 * faceAreaSquareMeters},
                           ExposedContribution{2, 0.125 * faceAreaSquareMeters},
                           ExposedContribution{0, 0.5 * faceAreaSquareMeters}};
    const auto separated = render::selectVoxelMaterial(chain, std::array{hotter, solid, intermediate});
    require(separated && *separated && (*separated)->sourcePoint == 0 &&
                (*separated)->temperatureKelvin == hotter.temperatureKelvin,
            "an intermediate temperature bridged two distinct appearance groups");

    auto liquid = solid;
    liquid.components = {{ironComponent, 0, 1, 0, 1, 0}};
    const std::array phases{ExposedContribution{0, 0.25 * faceAreaSquareMeters},
                            ExposedContribution{1, 0.375 * faceAreaSquareMeters},
                            ExposedContribution{2, 0.25 * faceAreaSquareMeters}};
    const auto phase = render::selectVoxelMaterial(phases, std::array{solid, liquid, intermediate});
    require(phase && *phase && (*phase)->sourcePoint == 0 && (*phase)->liquidVolumeFraction == 0,
            "an intervening liquid state split numerically equivalent solid states");
}
} // namespace

void checkMaterialSubdivision() {
    checkRecoveredSubdivision();
    checkRecoveredTextureBoundary();
    checkFixedRepresentative();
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

    auto roundedHot = hot;
    roundedHot.temperatureKelvin = std::nextafter(hot.temperatureKelvin, 3000);
    roundedHot.components[0].liquidVolumeCubicMeters = std::nextafter(hot.components[0].liquidVolumeCubicMeters, 1);
    require(hot.temperatureKelvin != roundedHot.temperatureKelvin, "fixture needs distinct temperatures");

    // The hot state contributes 9/16 of a face's iron area and the cool state 1/2.
    // Halving the hot patch preserves its total area but each part has a smaller share than the cool patch.
    const std::array original{ExposedContribution{0, 0.5 * faceAreaSquareMeters},
                              ExposedContribution{1, 0.75 * faceAreaSquareMeters}};
    const std::array divided{ExposedContribution{0, 0.375 * faceAreaSquareMeters},
                             ExposedContribution{2, 0.375 * faceAreaSquareMeters},
                             ExposedContribution{1, 0.5 * faceAreaSquareMeters}};
    const auto before = render::selectVoxelMaterial(original, std::array{cool, hot});
    const auto after = render::selectVoxelMaterial(divided, std::array{hot, cool, roundedHot});
    const auto reordered = render::selectVoxelMaterial(divided, std::array{roundedHot, cool, hot});
    require(before && *before && after && *after && reordered && *reordered, "a voxel lost its exposed S04 material");
    require((*reordered)->texture == (*after)->texture &&
                (*reordered)->temperatureKelvin == (*after)->temperatureKelvin &&
                (*reordered)->liquidVolumeFraction == (*after)->liquidVolumeFraction &&
                (*reordered)->sourcePoint != (*after)->sourcePoint,
            "texture grouping or its physical representative depended on point order");
    require((*before)->component == ironComponent && (*after)->component == ironComponent &&
                (*before)->temperatureKelvin == hot.temperatureKelvin &&
                (*after)->temperatureKelvin == hot.temperatureKelvin && (*before)->liquidVolumeFraction == 0.5 &&
                (*after)->liquidVolumeFraction == 0.5 && (*before)->texture == (*after)->texture &&
                (*before)->textureIdentifier == (*after)->textureIdentifier,
            std::format("expected both iron appearances at 2800 K and liquid volume fraction 0.5, got {} and {} K",
                        (*before)->temperatureKelvin, (*after)->temperatureKelvin));

    auto warm = cool;
    warm.temperatureKelvin = hot.temperatureKelvin;
    const auto tiedArea = 0.5 * faceAreaSquareMeters;
    const auto roundedArea = std::nextafter(tiedArea, faceAreaSquareMeters);
    const std::array tied{ExposedContribution{0, tiedArea}, ExposedContribution{1, tiedArea}};
    const std::array dividedTie{ExposedContribution{0, roundedArea * 0.5}, ExposedContribution{1, tiedArea},
                                ExposedContribution{2, roundedArea * 0.5}};
    const auto originalTie = render::selectVoxelMaterial(tied, std::array{warm, cool});
    const auto splitTie = render::selectVoxelMaterial(dividedTie, std::array{warm, cool, warm});
    require(originalTie && *originalTie && splitTie && *splitTie, "tied surfaces lost their appearance");
    require((*originalTie)->temperatureKelvin == cool.temperatureKelvin &&
                (*splitTie)->temperatureKelvin == cool.temperatureKelvin &&
                (*originalTie)->texture == (*splitTie)->texture,
            std::format("one ULP of area changed the {} K tied texture to {} K, for areas {:a} and {:a} m²",
                        (*originalTie)->temperatureKelvin, (*splitTie)->temperatureKelvin, tiedArea, roundedArea));
}
} // namespace derivean::engine::test::voxelReplay
