#include "lava-drainage/fn/DrainLava.hpp"

#include "lava-foundation/fn/ChannelSupport.hpp"
#include "lava-spreading/fn/LavaVelocity.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-lava/fn/LavaChannel.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-terrain/schema/Terrain.hpp"
#include "world-voxel/constant/VoxelSize.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace derivean::simulation::planet {
namespace {

bool validInputs(const world::TerrainRift& rift, const world::LavaDeposit& opening, const ChannelSupport& support,
                 const LavaPulse& pulse) {
    const auto nonnegative = [](double value) {
        return value >= 0. && std::isfinite(value);
    };
    return rift.halfMouthMeters > 0. && rift.markerIndex == pulse.markerIndex && rift.lava.roofMeters == 0. &&
           rift.lava.gapMeters == 0. && nonnegative(rift.lava.fillMeters) && opening.floorMass >= 0 &&
           (!opening.floorMass || opening.markerIndex == rift.markerIndex) && opening.roofMass == 0 &&
           opening.gapVolumeCubicMeters == 0. && pulse.delivered.mass >= 0 &&
           pulse.densityKilogramsPerCubicMeter > 0. && std::isfinite(pulse.densityKilogramsPerCubicMeter) &&
           pulse.viscosityPascalSeconds > 0. && std::isfinite(pulse.viscosityPascalSeconds) &&
           std::isfinite(pulse.outletHeightMeters) && nonnegative(pulse.gravityMetersPerSecondSquared) &&
           nonnegative(pulse.durationSeconds) && nonnegative(pulse.liquidTemperatureKelvin) &&
           nonnegative(pulse.cooling.skinTemperatureKelvin) && nonnegative(pulse.cooling.roofMeters) &&
           nonnegative(pulse.cooling.floorMeters) && nonnegative(support.weightNewtonsPerCubicMeter) &&
           nonnegative(support.tensileStrengthPascals);
}

// Trace the axis in equal-area coordinates. A low tip cannot drain across a
// higher sill. Sample both ends and the intervening profile at voxel spacing
// for short tips, with a ceiling of 64 intervals per tip on long fractures.
std::optional<double> drainageHeadMeters(const world::Terrain& terrain, const world::TerrainRift& rift,
                                         double ceilingMeters) {
    const double radius = terrain.radiusMeters;
    const auto& axes = rift.frame.axes;
    const auto columnAt = [&](double alongMeters) {
        const double angle = alongMeters / radius;
        const auto direction = world::addVectors(world::scaleVector(axes[2], std::cos(angle)),
                                                 world::scaleVector(axes[1], std::sin(angle)));
        return world::terrainColumn(terrain, direction);
    };
    const auto intervals =
        static_cast<int>(std::clamp(std::ceil(rift.tipLengthMeters / world::voxelEdgeMeters), 2., 64.));
    double lowestSill = ceilingMeters;
    for (double side : {-1., 1.}) {
        double sill = -std::numeric_limits<double>::infinity();
        for (int index = 0; index <= intervals; ++index) {
            const double along =
                rift.halfLengthMeters - rift.tipLengthMeters * (static_cast<double>(index) / intervals);
            auto column = columnAt(side * along);
            // At the exact tip roundoff can place the ray on our own flank
            // or inside a rectangular end wall. Read the exterior limit.
            if (index == 0 && column.faultMarkerIndex == rift.markerIndex) {
                column = columnAt(side * (along + radius * world::projectionRoundoff));
            }
            const double height = world::equivalentHeightMeters(radius, column.surfaceHeightMeters);
            if (!std::isfinite(height)) {
                return {};
            }
            sill = std::max(sill, height);
            if (sill >= lowestSill || rift.tipLengthMeters == 0.) {
                break;
            }
        }
        lowestSill = std::min(lowestSill, sill);
    }
    // A ray moved to the exterior limit can bias a level sill downhill
    // by the angular projection error. Require a head resolved at the
    // same metric precision used for the contact at the source.
    const double head = ceilingMeters - lowestSill;
    return head <= radius * world::projectionRoundoff ? 0. : head;
}

double volumeCubicMeters(world::QuantityCount mass, double density) {
    return world::massKilograms({.mass = mass}) / density;
}

// Never round a floor below the overlap or frozen front. Search only if
// projecting the exact counts back through the same inverse as fitChannel
// crosses the bound. One binary64 rounding can span many mass quanta.
std::optional<double> retainedDepthMeters(const world::TerrainRift& rift, double density,
                                          world::QuantityCount belowRoof, double lowerBoundMeters,
                                          world::QuantityCount& drained) {
    const auto depth = [&](world::QuantityCount removed) {
        return world::lavaChannelFillMeters(rift, volumeCubicMeters(belowRoof - removed, density));
    };
    double retained = depth(drained);
    if (retained < lowerBoundMeters) {
        auto rejected = drained;
        drained = 0;
        while (rejected - drained > 1) {
            const auto candidate = drained + (rejected - drained) / 2;
            const double height = depth(candidate);
            if (!std::isfinite(height)) {
                return {};
            }
            if (height < lowerBoundMeters) {
                rejected = candidate;
            } else {
                drained = candidate;
            }
        }
        retained = depth(drained);
    }
    if (!std::isfinite(retained)) {
        return {};
    }
    return retained;
}

} // namespace

bool drainLava(const world::Terrain& terrain, const world::TerrainRift& rift, const world::LavaDeposit& opening,
               const ChannelSupport& support, LavaPulse& pulse, double& gapVolumeCubicMeters) {
    if (!validInputs(rift, opening, support, pulse) ||
        !(terrain.radiusMeters > 0. && std::isfinite(terrain.radiusMeters))) {
        return false;
    }
    const double density = pulse.densityKilogramsPerCubicMeter;
    const double area = world::lavaChannelAreaSquareMeters(rift);
    const double limit = area > 0. ? world::lavaChannelCapacityMeters(rift) : 0.;
    world::QuantityCount capacity{};
    if (!(area >= 0. && std::isfinite(area) && limit >= 0. && std::isfinite(limit)) ||
        (limit > 0. && !world::quantizeMass(density * world::lavaChannelVolumeCubicMeters(rift, limit), capacity)) ||
        capacity < opening.floorMass) {
        return false;
    }
    const auto missing = capacity - opening.floorMass;
    const auto admitted = std::min(pulse.delivered.mass, missing);
    const auto solidFill = [&]() {
        pulse.floorMass = admitted;
        pulse.roofMass = 0;
        pulse.drainedMass = 0;
        gapVolumeCubicMeters = 0.;
        return true;
    };

    // A continuous bridge requires filling to the low lip. Below the
    // overlap the walls widen, so that part stays in the floor. The
    // lower freezing front starts on the previously emplaced rock.
    const double lower = std::max(rift.overlapMeters, rift.lava.fillMeters + pulse.cooling.floorMeters);
    if (!admitted || admitted < missing || pulse.durationSeconds == 0. || pulse.gravityMetersPerSecondSquared == 0. ||
        pulse.cooling.roofMeters >= limit - lower) {
        return solidFill();
    }
    const auto melting = silicateMeltingInterval(0.);
    if (!melting) {
        return false;
    }
    // A separated liquid can still carry latent heat at the solidus.
    if (pulse.liquidTemperatureKelvin < melting->solidusKelvin ||
        pulse.cooling.skinTemperatureKelvin > melting->solidusKelvin) {
        return solidFill();
    }
    world::QuantityCount roof{};
    if (!world::quantizeMass(density * (area * pulse.cooling.roofMeters), roof)) {
        return false;
    }
    const double thickness = volumeCubicMeters(roof, density) / area;
    const double ceiling = limit - thickness;
    if (roof >= admitted || ceiling <= lower || !supportsLavaRoof(rift, thickness, support)) {
        return solidFill();
    }

    // The outlet is the current surface, including the old floor.
    const double bottom =
        world::equivalentHeightMeters(terrain.radiusMeters, pulse.outletHeightMeters) - rift.lava.fillMeters;
    const auto head = drainageHeadMeters(terrain, rift, bottom + ceiling);
    if (!head || !std::isfinite(*head)) {
        return false;
    }
    if (*head <= 0.) {
        return solidFill();
    }

    // USGS, Kīlauea, June 5 1998, describes drainage during a supply pause.
    // Approximate that event by one covered discharge estimate at shutoff.
    // Only the layer above the sill can escape. Hold its initial speed for
    // at most one supply duration, then freeze all remaining material.
    // Width cancels between discharge and storage in the untapered reach.
    const double depth = std::min(*head, ceiling - lower);
    const auto speed =
        lavaVelocityMetersPerSecond(depth, rift.halfLengthMeters, *head, pulse.gravityMetersPerSecondSquared, density,
                                    pulse.viscosityPascalSeconds, true);
    if (!speed || !std::isfinite(*speed) || *speed < 0.) {
        return false;
    }
    const double length = 2. * (rift.halfLengthMeters - rift.tipLengthMeters);
    const double fraction = std::min(1., *speed * pulse.durationSeconds / length);
    world::QuantityCount drained{};
    if (!world::quantizeMass(density * (area * (depth * fraction)), drained)) {
        return false;
    }
    drained = std::min(drained, admitted - roof);
    const auto retained =
        retainedDepthMeters(rift, density, capacity - roof, std::max(lower, ceiling - *head), drained);
    if (!retained) {
        return false;
    }
    const double space = (limit - *retained - thickness) * area;
    const double gap = std::min(space, volumeCubicMeters(drained, density));
    if (gap <= 0. || *retained + gap / area <= *retained) {
        return solidFill();
    }
    pulse.floorMass = admitted - roof - drained;
    pulse.roofMass = roof;
    pulse.drainedMass = drained;
    gapVolumeCubicMeters = gap;
    return true;
}

} // namespace derivean::simulation::planet
