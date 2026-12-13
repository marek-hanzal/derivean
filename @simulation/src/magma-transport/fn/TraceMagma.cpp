#include "magma-transport/fn/TraceMagma.hpp"

#include "magma-cooling/fn/CoolMagma.hpp"
#include "magma-friction/fn/FissureVelocity.hpp"
#include "magma-source/fn/SeparateMagma.hpp"
#include "mantle-rheology/fn/MantleRheology.hpp"
#include "silicate-thermal/constant/SilicateEnergy.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::planet {
namespace {

bool validFeed(const MagmaFeed& feed, const MagmaContact& contact, world::MagmaAmount assigned) {
    const auto& source = feed.source;
    const auto& liquid = source.liquid;
    const auto positive = [](double value) {
        return value > 0. && std::isfinite(value);
    };
    const auto nonnegative = [](double value) {
        return value >= 0. && std::isfinite(value);
    };
    return liquid.mass >= 0 && liquid.internalEnergy >= 0 && (!liquid.mass == !liquid.internalEnergy) &&
           assigned.mass >= 0 && assigned.mass <= liquid.mass && assigned.internalEnergy >= 0 &&
           assigned.internalEnergy <= liquid.internalEnergy && (!assigned.mass == !assigned.internalEnergy) &&
           nonnegative(source.temperatureKelvin) && source.meltMassFraction >= 0. && source.meltMassFraction <= 1. &&
           nonnegative(feed.host.shearModulusPascals) && nonnegative(feed.host.tensileStrengthPascals) &&
           positive(feed.hostTemperatureKelvin) && feed.pressurePascals >= 0. && feed.pressurePascals <= 10.e9 &&
           positive(feed.densityKilogramsPerCubicMeter) && positive(feed.hostDensityKilogramsPerCubicMeter) &&
           nonnegative(feed.gravityMetersPerSecondSquared) && positive(feed.conductivityWattsPerMeterKelvin) &&
           nonnegative(feed.upwellingKilograms) && positive(feed.collectingAreaSquareMeters) &&
           nonnegative(feed.seconds) &&
           std::abs(world::computeVectorLengthSquared(contact.direction) - 1.) <= world::projectionRoundoff &&
           positive(contact.outletHeightMeters - contact.sourceHeightMeters) && nonnegative(contact.mouthWidthMeters) &&
           positive(contact.halfLengthMeters) && contact.tipLengthMeters >= 0. &&
           contact.tipLengthMeters <= contact.halfLengthMeters &&
           magmaFootprintSquareMeters(contact) <= feed.collectingAreaSquareMeters;
}

bool openFeeder(const MagmaFeed& feed, double fraction, MagmaPath& path) {
    const auto response =
        mantleResponse(path.sourceTemperatureKelvin, 1., path.hostTemperatureKelvin, feed.densityKilogramsPerCubicMeter,
                       feed.gravityMetersPerSecondSquared, feed.source.solidusKelvin);
    if (!response) {
        return false;
    }
    const double gradient = (feed.hostDensityKilogramsPerCubicMeter - response->densityKilogramsPerCubicMeter) *
                            feed.gravityMetersPerSecondSquared;
    const double modulus = feed.host.shearModulusPascals;
    if (gradient <= 0. || modulus == 0.) {
        return true;
    }

    // Davis, Rivalta & Dahm (2020), (1)-(5). A closing lower tip gives p = 2 gradient radius / 3.
    // Use the resident lens as an elastic scale, independent of how much recharge arrives this tick.
    constexpr double poissonRatio = 0.25;
    const double volume = path.availableMeltKilograms * fraction / feed.densityKilogramsPerCubicMeter;
    const double radius = std::sqrt(std::sqrt(9. * modulus * volume / (16. * (1. - poissonRatio) * gradient)));
    path.pressureHeadPascals = 2. * gradient * radius / 3.;
    if (!std::isfinite(path.pressureHeadPascals)) {
        return false;
    }
    const double excess = path.pressureHeadPascals - feed.host.tensileStrengthPascals;
    if (excess <= 0.) {
        return true;
    }

    // Linear compliance at fixed radius. Use only the excess for dilation.
    // The local buoyancy gradient drives the slug, without adding the head a second time.
    const double meanWidth = volume / (std::numbers::pi * radius * radius);
    path.feederWidthMeters = std::min(meanWidth * (excess / path.pressureHeadPascals), path.mouthWidthMeters);
    const auto velocity = fissureVelocityMetersPerSecond(
        gradient, path.feederWidthMeters, feed.densityKilogramsPerCubicMeter, response->dynamicViscosityPascalSeconds);
    if (!velocity) {
        return false;
    }
    path.velocityMetersPerSecond = *velocity;
    return true;
}

bool completeTransit(const MagmaFeed& feed, const MagmaContact& contact, double fraction, world::MagmaAmount assigned,
                     MagmaPath& path) {
    const auto& liquid = feed.source.liquid;
    const double length = path.outletHeightMeters - path.sourceHeightMeters;
    const double duration = length / path.velocityMetersPerSecond;
    const double initial = world::specificEnergyJoulesPerKilogram(liquid.internalEnergy, liquid.mass);
    const double wall = silicateHeatCapacityJoulesPerKilogramKelvin * path.hostTemperatureKelvin;
    const double capacity = (initial - wall) / (path.sourceTemperatureKelvin - path.hostTemperatureKelvin);
    const double diffusivity = feed.conductivityWattsPerMeterKelvin / (feed.densityKilogramsPerCubicMeter * capacity);
    const auto cooling =
        coolMagma({path.feederWidthMeters, diffusivity, duration, initial, wall, feed.pressurePascals});
    if (!cooling) {
        return false;
    }
    // Count only completed pulses. The lagged part still belongs to the source.
    if (cooling->travelSeconds >= feed.seconds) {
        return true;
    }
    const double crossSection = path.feederWidthMeters * (2. * contact.halfLengthMeters - contact.tipLengthMeters);
    const double maximum =
        feed.densityKilogramsPerCubicMeter * crossSection * path.velocityMetersPerSecond * feed.seconds;
    const double requested =
        fraction * std::min(path.availableMeltKilograms, feed.upwellingKilograms * feed.source.meltMassFraction);
    world::QuantityCount mass{};
    if (!world::quantizeMass(std::min(requested, maximum) * (1. - cooling->travelSeconds / feed.seconds), mass)) {
        return false;
    }
    mass = std::min(mass, liquid.mass - assigned.mass);
    if (!mass) {
        return true;
    }
    // Round one cumulative energy share for all outlets of the same donor.
    const auto cumulative = takeMagma(liquid, assigned.mass + mass);
    if (!cumulative || cumulative->internalEnergy <= assigned.internalEnergy) {
        return false;
    }
    path.transfer.extracted = {mass, cumulative->internalEnergy - assigned.internalEnergy};
    path.travelSeconds = cooling->travelSeconds;
    if (!cooling->meltMassFraction) {
        path.riseMeters = length * (path.travelSeconds / duration);
        return true;
    }
    path.riseMeters = length;
    world::QuantityCount cooled{};
    if (!world::quantizeHeat(world::massKilograms({.mass = mass}) * cooling->finalJoulesPerKilogram, cooled)) {
        return false;
    }
    const auto arrival = separateMagma({mass, std::min(cooled, path.transfer.extracted.internalEnergy)}, 0.);
    if (!arrival) {
        return false;
    }
    path.transfer.delivered = arrival->liquid;
    return true;
}

} // namespace

double magmaFootprintSquareMeters(const MagmaContact& contact) {
    return contact.mouthWidthMeters * (2. * contact.halfLengthMeters - contact.tipLengthMeters);
}

std::optional<MagmaPath> traceMagma(const MagmaFeed& feed, const MagmaContact& contact, world::MagmaAmount assigned) {
    if (!validFeed(feed, contact, assigned)) {
        return {};
    }
    MagmaPath path{.cellIndex = contact.cellIndex,
                   .markerIndex = contact.markerIndex,
                   .direction = contact.direction,
                   .sourceHeightMeters = contact.sourceHeightMeters,
                   .outletHeightMeters = contact.outletHeightMeters,
                   .sourceTemperatureKelvin = feed.source.temperatureKelvin,
                   .hostTemperatureKelvin = feed.hostTemperatureKelvin,
                   .mouthWidthMeters = contact.mouthWidthMeters,
                   .upwellingKilograms = feed.upwellingKilograms,
                   .availableMeltKilograms = world::massKilograms({.mass = feed.source.liquid.mass})};
    const double fraction = magmaFootprintSquareMeters(contact) / feed.collectingAreaSquareMeters;
    if (!feed.seconds || !fraction || !feed.source.liquid.mass || !feed.upwellingKilograms ||
        path.sourceTemperatureKelvin <= path.hostTemperatureKelvin) {
        return path;
    }
    if (!openFeeder(feed, fraction, path) ||
        (path.velocityMetersPerSecond > 0. && !completeTransit(feed, contact, fraction, assigned, path))) {
        return {};
    }
    return path;
}

} // namespace derivean::simulation::planet
