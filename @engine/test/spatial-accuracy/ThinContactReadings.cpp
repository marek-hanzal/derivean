#include "ThinContactChecks.hpp"

#include "SpatialReadingFixtures.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-section/fn/ReadExactSection.hpp"
#include "matter-section/fn/ReadSectionTrace.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <numeric>
#include <optional>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using namespace fixtures;
constexpr double voxelEdgeMeters = voxelGrid::VoxelEdgeMeters;
// The reference uses the stored binary64 bounds. This covers the sum of at most a few
// dozen rounded patch areas and the conversion from normalized cut coordinates to metres.
constexpr double areaToleranceSquareMeters = 1e-16;
constexpr double lengthToleranceMeters = 1e-16;
// An endpoint on either long planet axis can round by half a binary64 spacing (2^-32 m).
constexpr double inputLengthToleranceMeters = 0x1p-31;

struct SectionLayer {
    double areaSquareMeters{};
    double minimumHorizontal = std::numeric_limits<double>::infinity();
    double maximumHorizontal = -std::numeric_limits<double>::infinity();
    double minimumVertical = std::numeric_limits<double>::infinity();
    double maximumVertical = -std::numeric_limits<double>::infinity();
};

void checkPoint(const ThinContactBody& body, world::Vector3Double localPosition,
                std::optional<std::uint32_t> component) {
    const auto position = world::addVectors(thinContactOriginMeters, localPosition);
    const auto reading = checked(world::readPosition(body.matter, position), "read the original planet point");
    require(reading.fields == body.matter->fields && reading.positionMeters == position &&
                reading.sample.has_value() == component.has_value() &&
                reading.material.has_value() == component.has_value(),
            std::format("wrong point authority or occupancy at planet XYZ ({:.9f}, {:.9f}, {:.9f}) m",
                        position.coordinateX, position.coordinateY, position.coordinateZ));
    if (component) {
        const auto& components = reading.sample->components;
        require(components.size() == 1 && components.front().component == *component,
                "the original planet point changed material layer");
        const bool lower = *component == lowerLayerComponent;
        const double density = lower ? lowerDensityKilogramsPerCubicMeter : upperDensityKilogramsPerCubicMeter;
        const double energyDensity = lower ? lowerEnergyJoulesPerCubicMeter : upperEnergyJoulesPerCubicMeter;
        // The S09e restriction contract bounds shifts of the original homogeneous densities at each point.
        compare(components.front().kilogramsPerCubicMeter, density, 1e-10 * density, "point component density (kg/m³)");
        compare(reading.sample->internalEnergyJoulesPerCubicMeter, energyDensity, 1e-10 * energyDensity,
                "point internal-energy density (J/m³)");
    }
}

void checkSection(const ThinContactBody& body, double startXMeters, double spanXMeters) {
    const auto cutOrigin = world::addVectors(thinContactOriginMeters, {startXMeters, 0.037109375, 0});
    const world::SectionPlane plane{cutOrigin, {spanXMeters, 0, 0}, {0, 0, voxelEdgeMeters}, true};
    const auto cut = checked(world::readExactSection(body.matter, plane), "read the exact XZ section");
    require(cut.fields == body.matter->fields && cut.precision == world::SectionPrecision::exactGeometry,
            "the section lost authority or exact geometry");
    std::array<SectionLayer, 2> layers;
    for (std::size_t index = 0; index < cut.patches.size(); ++index) {
        const auto& patch = cut.patches[index];
        const auto component = world::pointComponents(*cut.fields, patch.point).front().component;
        auto& layer = layers.at(component - lowerLayerComponent);
        layer.areaSquareMeters += patch.areaSquareMeters;
        world::SectionCoordinate probe{};
        for (const auto& coordinate : patch.polygon) {
            layer.minimumHorizontal = std::min(layer.minimumHorizontal, coordinate.horizontal);
            layer.maximumHorizontal = std::max(layer.maximumHorizontal, coordinate.horizontal);
            layer.minimumVertical = std::min(layer.minimumVertical, coordinate.vertical);
            layer.maximumVertical = std::max(layer.maximumVertical, coordinate.vertical);
            probe.horizontal += coordinate.horizontal;
            probe.vertical += coordinate.vertical;
        }
        const double count = static_cast<double>(patch.polygon.size());
        const auto trace =
            checked(world::readSectionTrace(cut, index, {probe.horizontal / count, probe.vertical / count}),
                    "read a trace inside the exact section polygon");
        require(trace.components.size() == 1 && trace.components.front().component == component,
                "section trace changed material layer");
    }
    const auto& [lower, upper] = layers;
    const auto checkExtent = [&](const SectionLayer& layer, const world::SpaceBox& box) {
        const double start = std::max(cutOrigin.coordinateX, box.lowerMeters.coordinateX);
        const double end = std::min(cutOrigin.coordinateX + spanXMeters, box.upperMeters.coordinateX);
        compare(layer.minimumHorizontal * spanXMeters, start - cutOrigin.coordinateX, lengthToleranceMeters,
                "cut left edge relative to plane origin (m)");
        compare(layer.maximumHorizontal * spanXMeters, end - cutOrigin.coordinateX, lengthToleranceMeters,
                "cut right edge relative to plane origin (m)");
        compare(layer.minimumVertical * voxelEdgeMeters, box.lowerMeters.coordinateZ - cutOrigin.coordinateZ,
                lengthToleranceMeters, "cut lower edge relative to plane origin (m)");
        compare(layer.maximumVertical * voxelEdgeMeters, box.upperMeters.coordinateZ - cutOrigin.coordinateZ,
                lengthToleranceMeters, "cut upper edge relative to plane origin (m)");
        compare(layer.areaSquareMeters, (end - start) * (box.upperMeters.coordinateZ - box.lowerMeters.coordinateZ),
                areaToleranceSquareMeters, "exact section area (m²)");
    };
    checkExtent(lower, body.lower);
    checkExtent(upper, body.upper);
    const double gapMeters = body.upper.lowerMeters.coordinateZ - body.lower.upperMeters.coordinateZ;
    compare((upper.minimumVertical - lower.maximumVertical) * voxelEdgeMeters, gapMeters, lengthToleranceMeters,
            "open band between layers in section (m)");
    if (startXMeters == 0) {
        const double widthMeters = (upper.maximumHorizontal - upper.minimumHorizontal) * spanXMeters;
        const double thicknessMeters = (upper.maximumVertical - upper.minimumVertical) * voxelEdgeMeters;
        compare(widthMeters, thinWidthMeters, inputLengthToleranceMeters, "prescribed thin-layer width (m)");
        compare(thicknessMeters, thinThicknessMeters, inputLengthToleranceMeters,
                "prescribed thin-layer thickness (m)");
        std::printf("thin contact section | width %.12f m, thickness %.12f m, gap %.9f m\n", widthMeters,
                    thicknessMeters, gapMeters);
    }
}

double horizontalOverlapArea(const world::SpaceBox& first, const world::SpaceBox& second) {
    return (std::min(first.upperMeters.coordinateX, second.upperMeters.coordinateX) -
            std::max(first.lowerMeters.coordinateX, second.lowerMeters.coordinateX)) *
           (std::min(first.upperMeters.coordinateY, second.upperMeters.coordinateY) -
            std::max(first.lowerMeters.coordinateY, second.lowerMeters.coordinateY));
}

std::size_t checkContactCrop(const ThinContactBody& body, world::SpaceBox trim, bool lowerSide) {
    const auto& bank = lowerSide ? body.lower : body.upper;
    const double wallHeightMeters = lowerSide ? bank.upperMeters.coordinateZ : bank.lowerMeters.coordinateZ;
    trim.lowerMeters.coordinateZ = trim.upperMeters.coordinateZ = wallHeightMeters;
    const auto component = lowerSide ? lowerLayerComponent : upperLayerComponent;
    const auto oppositeComponent = lowerSide ? upperLayerComponent : lowerLayerComponent;
    double sharedSquareMeters = 0;
    double freeSquareMeters = 0;
    std::size_t sharedPatches = 0;
    for (const auto owner : world::closedCandidates(*body.matter, trim)) {
        if (world::pointComponents(*body.matter->fields, owner).front().component != component) {
            continue;
        }
        const auto reading = checked(world::readMatterContacts(body.matter, owner, trim), "read the layer boundary");
        require(reading.fields == body.matter->fields, "contact crop read stale fields");
        for (const auto& patch : reading.patches) {
            require(patch.outwardUnitNormal == world::Vector3Double{0, 0, lowerSide ? 1.0 : -1.0},
                    "layer face normal does not point out of its owner");
            require(patch.positionMeters.coordinateZ == wallHeightMeters,
                    "the layer face centroid left the original boundary");
            require(patch.ownerState.components.size() == 1 &&
                        patch.ownerState.components.front().component == component &&
                        patch.oppositeState.has_value() == patch.oppositePoint.has_value(),
                    "layer boundary lost an owner trace or gained a trace in vacuum");
            if (patch.oppositeState) {
                require(patch.oppositeState->components.size() == 1 &&
                            patch.oppositeState->components.front().component == oppositeComponent,
                        "shared area did not have the other layer on its far side");
                sharedSquareMeters += patch.areaSquareMeters;
                ++sharedPatches;
            } else {
                freeSquareMeters += patch.areaSquareMeters;
            }
        }
    }
    const double expectedShared = body.lower.upperMeters.coordinateZ == body.upper.lowerMeters.coordinateZ
                                      ? horizontalOverlapArea(body.upper, trim)
                                      : 0;
    compare(sharedSquareMeters, expectedShared, areaToleranceSquareMeters, "physical common face area (m²)");
    compare(freeSquareMeters, horizontalOverlapArea(bank, trim) - expectedShared, areaToleranceSquareMeters,
            "free boundary area (m²)");
    return sharedPatches;
}
} // namespace

std::size_t checkThinContactReadings(const ThinContactBody& body) {
    constexpr double horizontal = 0.0625;
    constexpr double depth = 0.037109375;
    const double upperStartMeters = body.upper.lowerMeters.coordinateZ - thinContactOriginMeters.coordinateZ;
    checkPoint(body, {horizontal, depth, lowerThicknessMeters / 2}, lowerLayerComponent);
    checkPoint(body, {horizontal, depth, upperStartMeters + thinThicknessMeters / 2}, upperLayerComponent);
    checkPoint(body, {0.00390625, depth, upperStartMeters + thinThicknessMeters / 2}, std::nullopt);
    if (upperStartMeters > lowerThicknessMeters) {
        checkPoint(body, {horizontal, depth, std::midpoint(lowerThicknessMeters, upperStartMeters)}, std::nullopt);
    }

    checkSection(body, 0, voxelEdgeMeters);
    checkSection(body, 0.0625, 0.0625);
    const auto narrowCrop = world::planetBox({{0.0625, 0.03125, 0}, {0.125, 0.09375, 0}}, thinContactOriginMeters);
    checkContactCrop(body, narrowCrop, true);
    checkContactCrop(body, narrowCrop, false);
    checkContactCrop(body, body.lower, false);
    return checkContactCrop(body, body.lower, true);
}
} // namespace derivean::engine::test::spatialAccuracy
