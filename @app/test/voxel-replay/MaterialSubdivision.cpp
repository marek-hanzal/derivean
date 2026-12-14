// This 266-line fixture shares S04 inputs and projected patches across the subdivision and tie checks.
#include "MaterialSubdivision.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include <array>
#include <cmath>
#include <limits>

namespace derivean::engine::test::voxelReplay {
namespace {
using namespace simulation::thermodynamics;
using voxelGrid::ExposedContribution;
constexpr double faceAreaSquareMeters = voxelGrid::VoxelEdgeMeters * voxelGrid::VoxelEdgeMeters;

void checkRecoveredSubdivision() {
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

void checkPartiallyMoltenMixture() {
    constexpr double pressurePascals = 10e9;
    const std::array laws{ironLaw(), forsteriteLaw()};
    const std::array fullMass{world::ComponentMass{ironComponent, 0.3}, world::ComponentMass{forsteriteComponent, 0.7}};
    const std::array halfMass{world::ComponentMass{ironComponent, 0.15},
                              world::ComponentMass{forsteriteComponent, 0.35}};
    const auto range = laws.back().temperatureRange(pressurePascals, EvaluationPurpose::occupiedVolume);
    require(range && range->transitionTemperaturesKelvin.size() == 1,
            "missing forsterite melting transition at 10 GPa");
    const std::array phase{LiquidMassFraction{forsteriteComponent, 0.5}};
    const auto hot = evaluateAtPressureAndTemperature(
        fullMass, laws, pressurePascals, range->transitionTemperaturesKelvin.front(), PhaseConstraints{phase});
    const auto cool = evaluateAtPressureAndTemperature(fullMass, laws, pressurePascals, 1500);
    require(hot.has_value() && cool.has_value(), "cannot prepare the 30/70 S04 mixture control");
    const double halfVolume = hot->volumeCubicMeters / 2;
    const double halfEnergy = hot->internalEnergyJoules / 2;
    const auto first = recoverFromVolumeAndEnergy(halfMass, laws, halfVolume, halfEnergy);
    const auto second = recoverFromVolumeAndEnergy(halfMass, laws, std::nextafter(halfVolume, 1), halfEnergy);
    require(first.has_value() && second.has_value(), "cannot recover the 30/70 S04 children");
    const std::array patches{ExposedContribution{0, 0.375 * faceAreaSquareMeters},
                             ExposedContribution{1, 0.5 * faceAreaSquareMeters},
                             ExposedContribution{2, 0.375 * faceAreaSquareMeters}};
    const std::array states{*first, *cool, *second};
    const auto selected = render::selectVoxelMaterial(patches, states);
    require(selected && *selected && (*selected)->component == forsteriteComponent && (*selected)->sourcePoint != 1,
            "the 1500 K patch won after independently recovering a half-molten 30/70 mixture");
    const auto& source = states[(*selected)->sourcePoint];
    const auto expected =
        render::selectVoxelMaterial(std::array{ExposedContribution{0, faceAreaSquareMeters}}, std::array{source});
    require(expected && *expected && (*selected)->texture == (*expected)->texture &&
                (*selected)->textureIdentifier == (*expected)->textureIdentifier,
            "mixture appearance did not use the selected child's exact texture");
}

void checkOpticalSupport() {
    ThermodynamicState solid{};
    solid.purpose = EvaluationPurpose::occupiedVolume;
    solid.volumeCubicMeters = 1;
    solid.temperatureKelvin = 2048;
    solid.components = {{ironComponent, 1, 0, 1, 0, 0}};
    constexpr double inputResolution = std::numeric_limits<float>::epsilon();
    const double resolutionKelvin = solid.temperatureKelvin * inputResolution;
    auto intermediate = solid;
    intermediate.temperatureKelvin += 1.5 * resolutionKelvin;
    auto hotter = solid;
    hotter.temperatureKelvin += 3 * resolutionKelvin;
    auto cool = solid;
    cool.temperatureKelvin = 1900;

    // The cool patch outweighs the direct support of each link. Summing a chain would change the winner.
    const std::array chain{
        ExposedContribution{1, 0.25 * faceAreaSquareMeters}, ExposedContribution{2, 0.125 * faceAreaSquareMeters},
        ExposedContribution{0, 0.5 * faceAreaSquareMeters}, ExposedContribution{3, 0.65625 * faceAreaSquareMeters}};
    const auto separated = render::selectVoxelMaterial(chain, std::array{hotter, solid, intermediate, cool});
    require(separated && *separated && (*separated)->sourcePoint == 3,
            "an intermediate temperature bridged two distinct appearance groups");

    // A small colder patch lies one input step from the children. The largest hot patch still represents them.
    auto firstChild = solid;
    firstChild.temperatureKelvin += resolutionKelvin;
    auto secondChild = firstChild;
    secondChild.temperatureKelvin = std::nextafter(firstChild.temperatureKelvin, 4096);
    const std::array nearEdge{
        ExposedContribution{0, 0.2 * faceAreaSquareMeters}, ExposedContribution{1, 0.3 * faceAreaSquareMeters},
        ExposedContribution{2, 0.25 * faceAreaSquareMeters}, ExposedContribution{3, 0.03125 * faceAreaSquareMeters}};
    const auto strongest = render::selectVoxelMaterial(nearEdge, std::array{firstChild, cool, secondChild, solid});
    require(strongest && *strongest && (*strongest)->sourcePoint == 2,
            "a small edge patch displaced the dominant child's real sample");

    auto liquid = solid;
    liquid.components = {{ironComponent, 0, 1, 0, 1, 0}};
    const std::array phases{ExposedContribution{0, 0.25 * faceAreaSquareMeters},
                            ExposedContribution{1, 0.375 * faceAreaSquareMeters},
                            ExposedContribution{2, 0.25 * faceAreaSquareMeters}};
    auto nearby = solid;
    nearby.temperatureKelvin += 0.75 * resolutionKelvin;
    const auto phase = render::selectVoxelMaterial(phases, std::array{solid, liquid, nearby});
    require(phase && *phase && (*phase)->sourcePoint == 0 && (*phase)->liquidVolumeFraction == 0,
            "an intervening liquid state split numerically equivalent solid states");

    auto halfMolten = solid;
    halfMolten.components = {{ironComponent, 0.5, 0.5, 0.5, 0.5, 0}};
    auto colder = halfMolten;
    colder.components.front().solidVolumeCubicMeters -= 0.75 * inputResolution;
    colder.components.front().liquidVolumeCubicMeters += 0.75 * inputResolution;
    halfMolten.temperatureKelvin += 0.75 * resolutionKelvin;
    const auto crossed = render::selectVoxelMaterial(phases, std::array{colder, liquid, halfMolten});
    require(crossed && *crossed && (*crossed)->sourcePoint == 0 &&
                (*crossed)->liquidVolumeFraction == colder.components.front().liquidVolumeCubicMeters,
            "nearby readings lost support across the two input coordinates");

    halfMolten.temperatureKelvin = solid.temperatureKelvin;
    const auto atLiquidFraction = [&](double fraction) {
        auto state = halfMolten;
        state.components.front().liquidVolumeCubicMeters = fraction;
        state.components.front().solidVolumeCubicMeters = 1 - fraction;
        return state;
    };
    const auto edgeMelt = atLiquidFraction(0.5 + inputResolution);
    const auto recoveredMelt = atLiquidFraction(std::nextafter(0.5, 0));
    const std::array mixture{
        ExposedContribution{0, 0.375 * faceAreaSquareMeters}, ExposedContribution{1, 0.875 * faceAreaSquareMeters},
        ExposedContribution{2, 0.375 * faceAreaSquareMeters}, ExposedContribution{3, 0.3125 * faceAreaSquareMeters}};
    const auto exact = render::selectVoxelMaterial(mixture, std::array{halfMolten, cool, halfMolten, edgeMelt});
    const auto rounded = render::selectVoxelMaterial(mixture, std::array{halfMolten, cool, recoveredMelt, edgeMelt});
    require(exact && *exact && rounded && *rounded && (*exact)->temperatureKelvin == solid.temperatureKelvin &&
                (*rounded)->temperatureKelvin == solid.temperatureKelvin && (*rounded)->sourcePoint == 2,
            "one binary64 step at the edge of melt support displaced the dominant hot source");
}
} // namespace

void checkMaterialSubdivision() {
    checkRecoveredSubdivision();
    checkRecoveredTextureBoundary();
    checkPartiallyMoltenMixture();
    checkOpticalSupport();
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

    const std::array dividedCool{ExposedContribution{0, tiedArea * 0.5}, ExposedContribution{1, tiedArea},
                                 ExposedContribution{2, tiedArea * 0.5}};
    const auto oppositeTie = render::selectVoxelMaterial(dividedCool, std::array{cool, warm, cool});
    require(oppositeTie && *oppositeTie, "subdividing the cool side of a tie lost its appearance");
    require((*oppositeTie)->temperatureKelvin == cool.temperatureKelvin &&
                (*oppositeTie)->texture == (*originalTie)->texture,
            std::format("subdividing the cool side of a tie chose {} K", (*oppositeTie)->temperatureKelvin));

    auto silicate = warm;
    silicate.components.front().component = forsteriteComponent;
    const std::array componentTie{ExposedContribution{0, roundedArea}, ExposedContribution{1, tiedArea}};
    const auto component = render::selectVoxelMaterial(componentTie, std::array{silicate, cool});
    require(component && *component && (*component)->component == ironComponent && (*component)->sourcePoint == 1,
            "one ULP of projected area displaced the lower component key in a tie");
}
} // namespace derivean::engine::test::voxelReplay
