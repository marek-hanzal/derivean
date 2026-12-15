#include "CheckRestoredGeometry.hpp"
#include "ProductionControl.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/ArchivedLayout.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-restoration/fn/RestoreInventory.hpp"
#include "planet-run/RunExpectations.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <algorithm>
#include <array>
#include <cstdint>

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

    const auto makePoint = [&](const world::MaterialVolume& extent) {
        const auto kilograms = world::materialVolumeCubicMeters(extent) / iron->volumeCubicMeters;
        return world::MaterialPointInput{
            extent, {{thermal::ironComponent, kilograms}}, kilograms * iron->internalEnergyJoules, {}};
    };
    const world::MaterialVolume firstHalf{{world::Vector3Double{0, 0, 0}, {0.5, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    const world::MaterialVolume detached{{world::Vector3Double{4, 0, 0}, {5, 0, 0}, {4, 1, 0}, {4, 0, 1}}};
    const world::MaterialVolume secondHalf{{world::Vector3Double{0.5, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    std::array points{makePoint(firstHalf), makePoint(detached), makePoint(secondHalf)};
    points[1].fieldGradients.push_back(momentumGradient);
    const world::SpatialLayout layout{{{-1, -1, -1}, {6, 2, 2}}, 0.5, 64};
    return checked(world::makeMatterView(points, 1, layout));
}

void checkContacts(const world::MatterView& source, const world::MatterView& restored) {
    constexpr std::uint32_t firstChild = 0;
    constexpr std::uint32_t secondChild = 2;
    const world::SpaceBox region{{0, 0, 0}, {1, 1, 1}};
    const auto before = checked(world::readMatterContactsWithExactCentroids(source, firstChild, region));
    const auto after = checked(world::readMatterContactsWithExactCentroids(restored, firstChild, region));
    require(before.patches.size() == after.patches.size() && before.exactCentroidsMeters == after.exactCentroidsMeters,
            "rebuilding the index changed contact geometry");
    bool foundSharedFace = false;
    for (std::size_t patch = 0; patch < before.patches.size(); ++patch) {
        const auto& original = before.patches[patch];
        const auto& rebuilt = after.patches[patch];
        require(original.oppositePoint == rebuilt.oppositePoint && original.polygonMeters == rebuilt.polygonMeters &&
                    original.positionMeters == rebuilt.positionMeters &&
                    original.areaSquareMeters == rebuilt.areaSquareMeters,
                "after restoration contact query resolved a different face or neighbor");
        foundSharedFace |= rebuilt.oppositePoint == secondChild && rebuilt.areaSquareMeters > 0;
    }
    require(foundSharedFace, "recovery must rebuild the contact shared by both adjacent volumes");
}
} // namespace

void checkRestoredGeometry() {
    checkOriginLayouts();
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
