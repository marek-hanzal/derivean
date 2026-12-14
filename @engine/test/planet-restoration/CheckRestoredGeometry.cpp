#include "CheckRestoredGeometry.hpp"
#include "ProductionControl.hpp"
#include "material-bisection/fn/BisectMaterialVolume.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/ArchivedLayout.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-restoration/fn/RestoreInventory.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/fn/RefinedPlanetLayers.hpp"
#include "refinement-graph/fn/RestrictRefinementOwners.hpp"
#include "spatial-accuracy/remap/ShiftedTetrahedra.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <optional>

namespace derivean::engine::test {
namespace {
using planetChecks::checked;
constexpr world::MaterialFieldGradient momentumGradient{world::MaterialFieldQuantity::momentumX, 0, {0.125, 0, 0}};

void checkOriginLayouts() {
    // Exercise every surface tessellation without running the gravity solver on a synthetic input.
    for (unsigned resolution = 0; resolution <= 2; ++resolution) {
        auto geometry = productionControlGeometry(resolution);
        double maximumMeters = 0;
        for (auto& point : geometry.points) {
            for (auto& corner : point.extent.cornersMeters) {
                corner.coordinateX *= 1 + 0x1p-14;
                maximumMeters = std::max(maximumMeters, corner.coordinateX);
            }
        }
        const auto count = geometry.points.size();
        const auto layout = [&] {
            const auto fields = checked(world::assembleMaterialFields(geometry.points, 1));
            return planetRestoration::archivedLayout(*fields, geometry.layerByPoint, count);
        };
        const auto connected = checked(layout());
        require(
            connected.coverage.upperMeters.coordinateX == maximumMeters && connected.maximumReferences == 27 * count,
            std::format("initial layout lost the X bound {:.17g} m or capacity for {} points", maximumMeters, count));
        auto& surface = geometry.points.back().extent.cornersMeters.back();
        const auto original = surface;
        surface.coordinateX += 0.125;
        const auto torn = layout();
        require(!torn && torn.error().contains("Inconsistent S07 shared vertex"),
                std::format("accepted a torn outer surface at {} points", count));
        surface = original;
        geometry.points.front().extent.cornersMeters.front().coordinateY = 0.125;
        const auto shifted = layout();
        require(!shifted && shifted.error().contains("Missing S07 central vertex"),
                std::format("accepted a disconnected center at {} points", count));
    }
}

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
    std::array points{makePoint(0), makePoint(4)};
    points[1].fieldGradients.push_back(momentumGradient);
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

void checkMixedSubdivision() {
    namespace remap = spatialAccuracy::remap;
    const world::MaterialPointInput regular{remap::shiftedRegular, {{0, 6}}, -3, {}};
    const world::MaterialPointInput adjacent{remap::adjacentRight, {{1, 3}}, 2, {}};
    const world::SpatialLayout layout{{{0, 0, 0}, {2, 2, 2}}, 2, 6};
    for (const auto& points : {std::array{regular, adjacent}, std::array{adjacent, regular}}) {
        const auto source = checked(world::makeMatterView(points, 1, layout));
        const auto refined = checked(world::refineMatter(source, std::array<std::uint32_t, 2>{1, 0}));
        require(refined.work.parentsSplit == 2 && refined.work.childrenValidated == 6,
                "control needs both an edge bisection and an interior coning");
        require(refined.changes[0].ancestorPoint == 0 && refined.changes[0].childPoints[1] == 2 &&
                    refined.changes[1].ancestorPoint == 1 &&
                    refined.changes[1].childPoints[1] == 1 + refined.changes[0].childPoints.size(),
                "S09e must append groups in ascending ancestor order even with reversed requests");
        const auto time = simulation::time::deepTimeBoundary(0, 16).value();
        const planetArchive::Archive archive{{1, 42, 1, 0}, refined.matter->fields, time, {0, 0, 0, 0, 0, 0}, {}};
        const auto bytes = checked(planetArchive::encodeArchive(archive));
        const auto opened = checked(planetArchive::decodeArchive(bytes));
        const auto restored = checked(planetRestoration::restoreInventory(*opened.matter, refined.matter->layout));
        require(restored->fields->extents.size() == refined.matter->fields->extents.size(),
                "mixed subdivision lost an S09e child");
        for (std::size_t point = 0; point < restored->fields->extents.size(); ++point) {
            require(restored->fields->extents[point].cornersMeters ==
                        refined.matter->fields->extents[point].cornersMeters,
                    "mixed subdivision changed an S09e child");
        }
    }
}

std::optional<world::Vector3Double> splitLocation(const world::MaterialVolume& owner) {
    const auto children = world::bisectMaterialVolume(owner, {1, 1, 1});
    if (!children) {
        return {};
    }
    const auto& child = children->front().cornersMeters;
    const auto difference = std::ranges::mismatch(child, owner.cornersMeters);
    require(difference.in1 != child.end(), "bisection did not insert an edge point");
    return *difference.in1;
}

std::vector<std::uint32_t> commonEdgeOwners(const world::MatterView& matter) {
    // Select a conforming fan on the actual moving supports. The longest representable edge
    // can change when a pressure or gravity correction moves the same tetrahedron.
    const auto& volumes = matter->fields->extents;
    for (const auto& volume : volumes) {
        const auto middle = splitLocation(volume);
        if (!middle) {
            continue;
        }
        const world::SpaceBox region{*middle, *middle};
        auto owners = world::closedCandidates(*matter, region);
        planetChecks::accept(simulation::refinement::restrictRefinementOwners(matter, region, owners));
        if (owners.size() > 1 && std::ranges::all_of(owners, [&](std::uint32_t owner) {
                return splitLocation(volumes.at(owner)) == middle;
            })) {
            return owners;
        }
    }
    throw std::runtime_error("moving S07 control has no conforming edge for S09e");
}

} // namespace

void checkRefinedRestore(const planetRun::Status& source) {
    // An independent archive control at the accepted k = 1 instant. The original run stays immutable.
    const auto& matter = source.snapshot->sample->matter;
    const auto owners = commonEdgeOwners(matter);
    const auto refined = checked(world::refineMatter(matter, owners));
    const auto count = refined.matter->fields->extents.size();
    require(count == matter->fields->extents.size() + owners.size() && refined.work.parentsSplit == owners.size(),
            "S09e did not bisect every owner of a shared edge");
    auto archive = checked(planetArchive::decodeArchive(checked(planetRestoration::encode(source))));
    archive.matter = refined.matter->fields;
    planetChecks::accept(planetRun::extendPlanetLayers(archive.layerByPoint, refined.changes, count));
    const auto restored = checked(planetRestoration::decode(checked(planetArchive::encodeArchive(archive)), 3, 1));
    archive.metadata.originRunIdentity = restored.runIdentity;
    require(checked(planetRestoration::encode(restored)) == checked(planetArchive::encodeArchive(archive)),
            "S09e restoration changed a moving child, layer, field or clock");
    std::printf("S10 | %zu moving owners at 10 s, S09e bisected %zu, restored %zu with exact layer and field bits\n",
                matter->fields->extents.size(), owners.size(), count);
}

void checkRestoredGeometry() {
    checkOriginLayouts();
    checkMixedSubdivision();
    const auto source = splitWithGap();
    const auto time = simulation::time::deepTimeBoundary(0, 16).value();
    planetArchive::Archive archive{{1, 42, 1, 0, 0.125}, source->fields, time, {2, 1, 2}, {}};
    const auto bytes = checked(planetArchive::encodeArchive(archive));
    auto opened = checked(planetArchive::decodeArchive(bytes));
    const auto restored = checked(planetRestoration::restoreInventory(*opened.matter, source->layout));
    const auto gap = checked(world::readPosition(restored, {2, 0, 0}));
    const auto detached = checked(world::readPosition(restored, {4.125, 0.125, 0.125}));
    require(!gap.material && detached.material && detached.material->point == 1,
            "load filled the gap or changed the distant owner");
    require(detached.sample && detached.sample->momentumKilogramMetersPerSecondPerCubicMeter.coordinateX == -0.015625,
            "load changed the resolved momentum gradient away from the centroid");
    checkContacts(source, restored);

    opened.matter = restored->fields;
    require(opened.layerByPoint == archive.layerByPoint && checked(planetArchive::encodeArchive(opened)) == bytes,
            "recovery changed authoritative inventory, owner order, gradient coefficients or exact clock bits");
    const auto production = planetRestoration::decode(bytes, 2);
    require(!production && production.error().contains("200 initial supports"),
            "production load accepted a three-owner inventory for a 200-point origin");
}
} // namespace derivean::engine::test
