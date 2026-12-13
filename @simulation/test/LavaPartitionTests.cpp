#include "SimulationTestSupport.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-lava/fn/LavaRelief.hpp"
#include "world-lava/fn/LavaStencil.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <numeric>

namespace derivean::simulation::test {
namespace {

using std::numbers::pi;
using std::numbers::sqrt3;
constexpr double referenceRadiusMeters = planet::planetReferenceRadiusMeters;
constexpr double sampleRadiusMeters = 1.125 * referenceRadiusMeters;
constexpr world::Vector3Double vent{2. / 3., -1. / 3., 2. / 3.};

world::Vector3Double tangent(double azimuth) {
    constexpr world::Vector3Double across{2. / 3., 2. / 3., -1. / 3.};
    constexpr world::Vector3Double along{-1. / 3., 2. / 3., 2. / 3.};
    return world::addVectors(world::scaleVector(across, std::cos(azimuth)),
                             world::scaleVector(along, std::sin(azimuth)));
}

// Invert Snyder (1987), 24-1. The azimuth is unchanged by the equal-area projection.
double centralAngle(double chordMeters) {
    return 2. * std::asin(chordMeters / (2. * referenceRadiusMeters));
}

world::Vector3Double direction(double chordMeters, double azimuth) {
    const double angle = centralAngle(chordMeters);
    return world::addVectors(world::scaleVector(vent, std::cos(angle)),
                             world::scaleVector(tangent(azimuth), std::sin(angle)));
}

// One cubic metre per square metre of solver area. Keep both station generation
// and cell ownership out of this check of the local reconstruction.
world::LavaLobe sector(double stationMeters, double azimuth) {
    const double inside = stationMeters == 32. ? 16. : .75 * stationMeters;
    const double outside = 1.5 * stationMeters;
    const double area = pi * (outside * outside - inside * inside) / 8.;
    return {vent, sqrt3 * outside, area, sqrt3 * inside, tangent(azimuth)};
}

void selectAll(world::LavaRelief& relief) {
    relief.offsets = {0, static_cast<std::uint32_t>(relief.lobes.size())};
    relief.indices.resize(relief.lobes.size());
    std::iota(relief.indices.begin(), relief.indices.end(), 0U);
}

void checkSample(int& failures, const world::LavaRelief& relief, double chordMeters, double azimuth,
                 double heightMeters, double chordSlope, double metersPerRadian) {
    const auto point = direction(chordMeters, azimuth);
    const auto height = world::lavaThicknessMeters(relief, 0, point, referenceRadiusMeters);
    const auto gradient = world::lavaGradient(relief, 0, point, referenceRadiusMeters, sampleRadiusMeters);

    // Independent spherical derivatives. At the pole every profile has zero first derivative.
    const double angle = centralAngle(chordMeters);
    const auto outward = world::subtractVectors(world::scaleVector(tangent(azimuth), std::cos(angle)),
                                                world::scaleVector(vent, std::sin(angle)));
    const double radial = chordSlope * referenceRadiusMeters * std::cos(.5 * angle) / sampleRadiusMeters;
    const double around = chordMeters == 0. ? 0. : metersPerRadian / (sampleRadiusMeters * std::sin(angle));
    const auto expected =
        world::addVectors(world::scaleVector(outward, radial), world::scaleVector(tangent(azimuth + pi / 2.), around));

    char inputs[160];
    std::snprintf(inputs, sizeof(inputs), "Lobe count %zu, outer radius %.10g m, chord %.10g m, azimuth %.10g rad",
                  relief.lobes.size(), relief.lobes.back().radiusMeters, chordMeters, azimuth);
    // A unit-vector rounding error spans about 1.4 nm here. Allow several such
    // errors over the shortest 27.7 m support and another inverse length for slope.
    requireSimulationNear(failures, inputs, height, heightMeters, 1.e-9, "m");
    requireSimulationNear(failures, inputs, world::computeVectorLength(world::subtractVectors(gradient, expected)), 0.,
                          1.e-9 / relief.lobes.front().radiusMeters, "m/m");
}

void checkSharedWeights(int& failures) {
    world::LavaRelief source;
    for (unsigned index = 0; index < 11; ++index) {
        source.lobes.push_back({vent, 32., 12. + index});
    }
    for (unsigned station = 32; station <= 256; station *= 2) {
        for (unsigned index = 0; index < 11; ++index) {
            auto contribution = sector(station, index * pi / 6.);
            contribution.volumeCubicMeters *= 1. / (index + 1.);
            source.lobes.push_back(contribution);
        }
    }
    source.lobes.push_back({direction(16., .8), 48., 800.});
    selectAll(source);
    source.offsets.push_back(source.offsets.back());
    auto indexed = source;
    world::indexLavaStencils(indexed);
    for (double distance : {0., 1., 16., 32., 96., 4096.}) {
        for (unsigned index = 0; index < 16; ++index) {
            const auto ray = direction(distance, pi * index / 8.);
            const auto sample = [&](const auto& relief, unsigned cell) {
                return world::lavaThicknessMeters(relief, cell, ray, referenceRadiusMeters);
            };
            requireSimulationCondition(
                failures, sample(source, 0) == sample(indexed, 0) && sample(indexed, 1) == 0.,
                "Repeated radii, stencil overflow, changing vents and an empty cell preserve summation order");
        }
    }
}

void checkUniformLayer(int& failures) {
    world::LavaRelief relief{.lobes = {{vent, sqrt3 * 16., pi * 16. * 16.}}};
    for (unsigned station = 32; station <= 8192; station *= 2) {
        for (unsigned index = 0; index < 8; ++index) {
            relief.lobes.push_back(sector(station, index * pi / 4.));
        }
    }
    selectAll(relief);

    // Eight angular weights sum to one. Each ring cancels the previous outer
    // kernel, leaving just the last taper, including its nonzero interior slope.
    constexpr double reach = sqrt3 * 12288.;
    const auto sample = [&](double chord) {
        const double remaining = std::max(0., 1. - chord * chord / (reach * reach));
        const double slope = -4. * chord * remaining / (reach * reach);
        for (double azimuth : {0., pi / 8., .173, 2.84, 5.61}) {
            checkSample(failures, relief, chord, azimuth, remaining * remaining, slope, 0.);
        }
    };
    for (double chord : {0., .125, 16., sqrt3 * 16., reach - 1., reach + 1.}) {
        sample(chord);
    }
    for (unsigned station = 32; station <= 8192; station *= 2) {
        sample(station);
        sample(1.5 * station);
        sample(sqrt3 * 1.5 * station);
    }
}

double integratedVolume(int& failures, const world::LavaRelief& relief, double peak, unsigned rays,
                        unsigned intervals) {
    bool bounded = true;
    const auto& lobe = relief.lobes.front();
    // Area is half the product of squared-chord width and angle. Simpson
    // (DLMF 3.5.7) is exact for each quadratic piece in squared chord.
    // Opposite rays pair to cos^4, with only harmonics 0, 2 and 4.
    const auto integrate = [&](double startSquared, double endSquared) {
        const double step = (endSquared - startSquared) / intervals;
        double sum = 0.;
        for (unsigned index = 0; index <= intervals; ++index) {
            const double chord = std::sqrt(startSquared + step * index);
            const double weight = index == 0 || index == intervals ? 1. : (index % 2 ? 4. : 2.);
            for (unsigned ray = 0; ray < rays; ++ray) {
                const auto point = direction(chord, 2. * pi * (ray + .25) / rays);
                const double height = world::lavaThicknessMeters(relief, 0, point, referenceRadiusMeters);
                bounded &= height >= 0. && height <= peak + 1.e-9;
                sum += weight * height;
            }
        }
        return sum * step * pi / (3. * rays);
    };
    const double split = lobe.innerRadiusMeters * lobe.innerRadiusMeters;
    const double inside = integrate(0., split);
    const double outside = integrate(split, lobe.radiusMeters * lobe.radiusMeters);
    requireSimulationCondition(failures, bounded, "Every sector sample stays between zero and the analytical peak");
    return inside + outside;
}

void checkSingleSector(int& failures, double stationMeters) {
    constexpr double axis = .37;
    const auto lobe = sector(stationMeters, axis);
    world::LavaRelief relief{.lobes = {lobe}};
    selectAll(relief);
    const double inner = lobe.innerRadiusMeters;
    const double outer = lobe.radiusMeters;

    // Inside the join the difference of the two kernels is a parabola
    // in squared chord. Its vertex is at a²b²/(a²+b²).
    const double summit = inner * outer / std::hypot(inner, outer);
    const double peak = stationMeters == 32. ? 8. / 15. : 2. / 5.;
    const double step = inner * 1.e-4;
    for (double chord : {0., step, .5 * inner, summit, inner - step, inner}) {
        const double fraction = chord / summit;
        const double squared = fraction * fraction;
        checkSample(failures, relief, chord, axis, peak * squared * (2. - squared),
                    4. * peak * fraction * (1. - squared) / summit, 0.);
    }
    for (double chord : {inner + step, .75 * outer, outer - step, outer, outer + step}) {
        const double remaining = std::max(0., 1. - chord * chord / (outer * outer));
        checkSample(failures, relief, chord, axis, 2. * remaining * remaining / 3.,
                    -8. * chord * remaining / (3. * outer * outer), 0.);
    }

    // At 45 degrees the summit has one quarter of its height and a purely
    // azimuthal derivative. Both the height and slope vanish at 90 degrees.
    for (double sign : {-1., 1.}) {
        checkSample(failures, relief, summit, axis + sign * pi / 4., peak / 4., 0., -sign * peak);
        checkSample(failures, relief, summit, axis + sign * pi / 2., 0., 0., 0.);
        checkSample(failures, relief, summit, axis + sign * .51 * pi, 0., 0., 0.);
    }
    checkSample(failures, relief, summit, axis + pi, 0., 0., 0.);

    // Halfway to the summit the radial polynomial is 7/16 of peak.
    // Probe simultaneous radial and angular slopes up to the lateral edge.
    for (double offset : {-pi / 6., .49 * pi}) {
        const double cosine = std::cos(offset);
        const double weight = cosine * cosine * cosine * cosine;
        const double height = 7. * peak * weight / 16.;
        checkSample(failures, relief, .5 * summit, axis + offset, height, 1.5 * peak * weight / summit,
                    -4. * std::tan(offset) * height);
    }

    const double coarse = integratedVolume(failures, relief, peak, 12, 2);
    const double fine = integratedVolume(failures, relief, peak, 34, 8);
    // Same directional roundoff as for heights, relative to the unit dose.
    const double tolerance = 1.e-9 * lobe.volumeCubicMeters;
    requireSimulationNear(failures, "Sector volume refinement", coarse, fine, tolerance, "m³");
    requireSimulationNear(failures, "Integrated sector recovers the delivered volume", fine, lobe.volumeCubicMeters,
                          tolerance, "m³");
}

} // namespace

int runLavaPartitionTests() {
    int failures{};
    checkSharedWeights(failures);
    checkUniformLayer(failures);
    checkSingleSector(failures, 32.);
    checkSingleSector(failures, 8192.);
    return failures;
}

} // namespace derivean::simulation::test
