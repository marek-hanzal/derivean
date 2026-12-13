#pragma once

#include "SimulationTestSupport.hpp"
#include "world-contact/fn/Window.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-voxel/constant/VoxelSize.hpp"

#include <cmath>
#include <limits>

namespace derivean::simulation::test {

inline void checkShallowCuts(int& failures) {
    using namespace world;
    const MetricCube cube{{}, {Vector3Double{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}, 1.};
    const CutPlane wall{{0., 1., 0.}, .32};
    constexpr double slope = 1.e-10;
    for (double orientation : {-1., 1.}) {
        ContactWindow window;
        for (const auto& axis : cube.axes) {
            for (double sign : {-1., 1.}) {
                intersection::restrictWindow(window, {scaleVector(axis, sign), .5});
            }
        }
        const CutPlane side{{slope, orientation, 0.}, orientation * wall.distanceMeters + .1 * slope};
        intersection::restrictWindow(window, wall);
        intersection::restrictWindow(window, side);
        // At y=0.32 the second cut ends near x=0.1. Use the actual
        // binary64 plane intercepts and allow roundoff on the unit cube.
        const double width = .5 + (side.distanceMeters - orientation * wall.distanceMeters) / slope;
        constexpr double tolerance = 128. * std::numeric_limits<double>::epsilon();
        const double area = intersection::planeArea(window, cube, wall).area;
        requireSimulationNear(failures, "Shallow cut at y=0.32, slope 1e-10", area, width, tolerance, "m^2");
        if (orientation < 0.) {
            requireSimulationNear(failures, "Triangular wedge between almost opposite walls",
                                  intersection::windowVolume(window, cube), .5 * slope * width * width, tolerance,
                                  "m^3");
        }
    }
}

void checkTerrainTips(int& failures, world::MaterialInventory inventory, const auto& measure) {
    using namespace world;
    const auto original = inventory.terrain->rifts.front();
    auto rift = original;
    rift.halfLengthMeters = 32.;
    rift.tipLengthMeters = 16.;
    const auto publish = [&] {
        inventory.terrain = buildTerrain(*inventory.grid, inventory.surfaceDisplacementsMeters, {rift});
        requireSimulationCondition(failures, inventory.terrain != nullptr, "Build synthetic closing fracture");
        return inventory.terrain != nullptr;
    };
    if (!publish()) {
        return;
    }
    const double radius = inventory.grid->planetRadiusMeters;
    const auto check = [&](const char* name, double across, double along, double rise, double edge, double fraction,
                           double contactArea = 0.) {
        const double sine = across / radius;
        const double cosine = std::sqrt(1. - sine * sine);
        const Vector3Double direction{sine, cosine * std::sin(along / radius), cosine * std::cos(along / radius)};
        const MetricCube cube{scaleVector(direction, radius + rise * (1. - rise / radius)), rift.frame.axes, edge};
        const auto sample = sampleMaterial(inventory, {}, cube);
        if (!sample) {
            requireSimulationCondition(failures, false, name);
            return;
        }
        const auto rock = measure(failures, inventory, *sample, cube, name);
        // Flat-frame integrals. Allow 32/R for tilt, 3*9/R for radial stretch,
        // and a few nanometres of centre rounding on the smallest probe.
        constexpr double tolerance = 2.e-5;
        requireSimulationNear(failures, name, rock.volumeCubicMeters / (edge * edge * edge), fraction, tolerance,
                              "solid fraction");
        if (contactArea > 0.) {
            double area = 0.;
            for (const auto& contact : sample->contacts) {
                area += contact.areaSquareMeters;
            }
            requireSimulationNear(failures, name, area / (edge * edge), contactArea, tolerance, "probe faces");
            requireSimulationCondition(failures, sample->components.size() == 2, name);
        }
    };
    constexpr double edge = voxelEdgeMeters;
    for (double sign : {-1., 1.}) {
        // At half scale the floor rises 9/16 per metre along the tip.
        // On the join only the outer half of the probe climbs that slope.
        const double slope = 9. / 16.;
        const double area = std::sqrt(1. + slope * slope);
        check("Tip floor", 0., sign * 24., -4.5, edge, .5, area);
        check("Floor meets narrowing end", 0., sign * 16., -9., edge, .5 + slope / 8., (1. + area) / 2.);
        // At x=1.25 the roof underside is (5k-8x)/3. The right
        // upper surface is 3(13k-x)/8, the mouth is at x=k.
        check("Inclined tip ceiling", 1.25, sign * 24., -2.5 + edge / 3., edge, .625);
        check("Sloping tip flank", 1.25, sign * 24., 1.96875 + edge / 8., edge, .375);
        check("Closing mouth wall", .5, sign * 24., .5, edge, .5, std::sqrt(257.) / 16.);

        // At the apex the entire changing section fits inside the cube.
        // Each side of the bed exchanges integral(42*(distance/16)^2)
        // from 0 to edge/2, or 7/1024 of the cube. Net change is zero.
        check("Probe centred on the apex", 0., sign * 32., 0., edge, .5);
        check("Apex raised rock", 0., sign * 32., edge / 2., edge, 7. / 1024.);
        check("Apex removed rock", 0., sign * 32., -edge / 2., edge, 1. - 7. / 1024.);
        check("Millimetre apex probe", 0., sign * 32., 0., .001, .5);
    }
    rift.halfLengthMeters = rift.tipLengthMeters;
    if (publish()) {
        check("Two tips meet without a plateau", 0., 0., -9., edge, .5 + 9. / 64., std::sqrt(337.) / 16.);
    }
    // A single voxel encloses the plateau and both ends of a 1:512
    // profile. The uplift is 42 * 2 * (8 + 8/3) / 512^3 cubic metres.
    rift = {17, rift.frame, 16. / 512., 1. / 512., 4. / 512., 8. / 512., 1. / 512., 12. / 512., 8. / 512.};
    if (publish()) {
        check("Both ends inside one probe", 0., 0., edge / 2., edge, 7. / 2048.);
        check("Conserved rock across three strips", 0., 0., 0., edge, .5);
    }
    checkShallowCuts(failures);
    rift = original;
    rift.halfLengthMeters = .04;
    rift.tipLengthMeters = 1.e-7;
    if (publish()) {
        // A rectangular slot removes 0.08/0.125 of the bed. The two
        // tips change the resulting fraction by at most 2e-7/0.125.
        check("Submicrometre tips with a wide opening", 0., 0., 0., edge, .18);
    }
    rift.tipLengthMeters = 0.;
    rift.halfLengthMeters = 16.;
    if (publish()) {
        check("A rectangular end still exposes a full wall", 0., 16., 0., edge, .25);
    }
}

} // namespace derivean::simulation::test
