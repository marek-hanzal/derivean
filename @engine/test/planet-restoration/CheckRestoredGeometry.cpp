#include "CheckRestoredGeometry.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/RunExpectations.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <span>

namespace derivean::engine::test {
namespace {
using planetChecks::checked;

world::MatterView splitWithGap() {
    namespace thermal = simulation::thermodynamics;
    const std::array components{world::ComponentMass{thermal::ironComponent, 1}};
    const std::array laws{thermal::ironLaw()};
    const auto iron = thermal::evaluateAtPressureAndTemperature(components, laws, 1e9, 1000);
    require(iron.has_value(), "cannot prepare the S04 iron control");

    const auto makePoint = [&](double startingMeters) {
        const world::MaterialVolume extent{{world::Vector3Double{startingMeters, 0, 0},
                                            {startingMeters + 1, 0, 0},
                                            {startingMeters, 1, 0},
                                            {startingMeters, 0, 1}}};
        const auto kilograms = world::materialVolumeCubicMeters(extent) / iron->volumeCubicMeters;
        return world::MaterialPointInput{
            extent, {{thermal::ironComponent, kilograms}}, kilograms * iron->internalEnergyJoules, {}};
    };
    const std::array points{makePoint(0), makePoint(4)};
    const world::SpatialLayout layout{{{-1, -1, -1}, {6, 2, 2}}, 0.5, 64};
    const auto source = checked(world::makeMatterView(points, 1, layout));
    auto refined = checked(world::refineMatter(source, std::array{std::uint32_t{0}}));
    require(refined.work.parentsSplit == 1 && refined.matter->fields->extents.size() == 3,
            "control must split an occupied tetrahedron into two children");
    return std::move(refined.matter);
}

void checkContacts(const world::MatterView& source, const world::MatterView& restored) {
    constexpr std::uint32_t firstChild = 0;
    constexpr std::uint32_t secondChild = 2;
    const world::SpaceBox region{{0, 0, 0}, {1, 1, 1}};
    const auto before = checked(world::readMatterContactsWithExactCentroids(source, firstChild, region));
    const auto after = checked(world::readMatterContactsWithExactCentroids(restored, firstChild, region));
    require(before.patches.size() == after.patches.size() && before.exactCentroidsMeters == after.exactCentroidsMeters,
            "rebuilding the index changed S09e contact geometry");
    bool foundSharedFace = false;
    for (std::size_t patch = 0; patch < before.patches.size(); ++patch) {
        const auto& original = before.patches[patch];
        const auto& rebuilt = after.patches[patch];
        require(original.oppositePoint == rebuilt.oppositePoint && original.polygonMeters == rebuilt.polygonMeters &&
                    original.positionMeters == rebuilt.positionMeters &&
                    original.areaSquareMeters == rebuilt.areaSquareMeters,
                "after restoration S09e resolved a different face or neighbor");
        foundSharedFace |= rebuilt.oppositePoint == secondChild && rebuilt.areaSquareMeters > 0;
    }
    require(foundSharedFace, "recovery must rebuild the contact shared by both children");
}
} // namespace

void checkRestoredGeometry() {
    const auto source = splitWithGap();
    const auto time = simulation::time::deepTimeBoundary(0, 16).value();
    planetArchive::Archive archive{{1, 42, 1, 0, 0.125}, source->fields, time, {2, 1, 2}, {}};
    const auto bytes = checked(planetArchive::encodeArchive(archive));
    const auto status = checked(planetRestoration::decode(bytes, 1, 1));
    const auto& snapshot = *status.snapshot;
    const auto& restored = snapshot.sample->matter;
    require(status.runIdentity == 2 && snapshot.runIdentity == 2 && status.origin && status.origin->runIdentity == 1 &&
                status.origin->revision == 1 && status.origin->time == time &&
                status.phase == planetRun::Phase::paused && status.targetStep == 0 &&
                status.configuration.mixingAmplitude == archive.metadata.mixingAmplitude,
            "a restored snapshot needs a fresh identity and the exact saved boundary");
    require(snapshot.layerByPoint == archive.layerByPoint && snapshot.initialPointCount == 200 &&
                restored->fields->extents.size() == 3,
            "loading must preserve the order of real owners and the initial resolution independently");
    require(snapshot.material.belongsTo(restored->fields) && snapshot.material.size() == 3 &&
                snapshot.mechanics.field->fields == restored->fields && snapshot.mechanics.volumes.size() == 3 &&
                snapshot.reference.fields == restored->fields,
            "the restored S04, S05 and surface columns must share the restored S01 fields");

    const auto gap = checked(world::readPosition(restored, {2, 0, 0}));
    const auto detached = checked(world::readPosition(restored, {4.125, 0.125, 0.125}));
    require(!gap.material && detached.material && detached.material->point == 1,
            "load filled the gap or changed the distant owner");
    checkContacts(source, restored);

    archive.metadata.originRunIdentity = status.runIdentity;
    require(checked(planetRestoration::encode(status)) == checked(planetArchive::encodeArchive(archive)),
            "capture after load changed authoritative inventory, owner order or exact clock bits");
}
} // namespace derivean::engine::test
