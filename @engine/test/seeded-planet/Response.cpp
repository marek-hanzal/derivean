#include "Study.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>
#include <cstdio>
#include <numeric>

namespace derivean::engine::test::seededStudy {
namespace {
double boundary(const world::MatterView& view, world::Vector3Double center, world::Vector3Double direction) {
    double inside = 0;
    const auto& bounds = view->layout.coverage;
    double outside = computeVectorLength(subtractVectors(bounds.upperMeters, bounds.lowerMeters));
    while (std::nextafter(inside, outside) != outside) {
        const double trial = std::midpoint(inside, outside);
        const auto candidate = world::readPosition(view, addVectors(center, scaleVector(direction, trial)));
        require(candidate.has_value(), "cannot locate the S01 face");
        (candidate->material ? inside : outside) = trial;
    }
    // Independently intersect the outgoing ray with the four planes of the final occupied element.
    const auto hit = world::readPosition(view, addVectors(center, scaleVector(direction, inside)));
    require(hit && hit->material && hit->fields == view->fields, "S08 missing final S01 surface element");
    const auto point = hit->material->point;
    double exitRadius = std::numeric_limits<double>::infinity();
    for (const auto& plane : volumePlanes(view->fields->extents.at(point))) {
        const double slope = computeDotProduct(direction, plane.inward);
        if (slope < 0) {
            exitRadius =
                std::min(exitRadius,
                         computeDotProduct(subtractVectors(plane.cornersMeters.front(), center), plane.inward) / slope);
        }
    }
    compare(inside, exitRadius, std::format("S08 point {} surface radius m", point), 32 * epsilon * inside);
    const auto ray = world::readSurfaceRay(view, center, direction);
    require(ray && ray->fields == view->fields && ray->crossings.size() == 1 && !ray->crossings.front().entering &&
                ray->crossings.front().point == point,
            "S08 free surface ray lost its occupied point");
    compare(ray->crossings.front().distanceMeters, inside, "S08 exit radius m", 8 * epsilon * inside);
    return inside;
}

std::size_t sample(const Initialization& result, world::Vector3Double position) {
    const auto reading = world::readPosition(result.sample->matter, position);
    require(reading && reading->fields == result.sample->matter->fields && reading->material,
            "missing S08 matter at the probe");
    return reading->material->point;
}

double report(const Initialization& result, std::size_t point) {
    const auto components = world::pointComponents(fields(result), point);
    const auto& state = result.material.at(point);
    const double fraction = ironFraction(fields(result), point);
    std::printf("  seed %llu amplitude %.9g | Fe %.17g kg (%.12g), Mg2SiO4 %.17g kg, internal %.17g J, "
                "%.12g Pa, %.12g K, liquid mass fractions %.12g %.12g\n",
                static_cast<unsigned long long>(result.settings.seed), result.settings.amplitude,
                components.front().kilograms, fraction, components.back().kilograms, state.internalEnergyJoules,
                state.pressurePascals, state.temperatureKelvin,
                state.components.front().liquidMassKilograms / components.front().kilograms,
                state.components.back().liquidMassKilograms / components.back().kilograms);
    return fraction;
}

void checkSignal(const Initialization& control, const Initialization& mixed, const Initialization& half,
                 std::size_t point) {
    const auto& source = control.material.at(point);
    const auto& full = mixed.material.at(point);
    const auto& reduced = half.material.at(point);
    const double original = ironFraction(fields(control), point);
    const double change = ironFraction(fields(mixed), point) - original;
    const auto location = std::format("point {} at full and half amplitude", point);
    require(std::abs(change) > 32 * epsilon, location + " unresolved Fe transfer");
    compare(ironFraction(fields(half), point) - original, 0.5 * change, location + " Fe fraction", 16 * epsilon);
    const double energyChange = full.internalEnergyJoules - source.internalEnergyJoules;
    const double tolerance = 16 * epsilon * std::abs(source.internalEnergyJoules);
    require(std::abs(energyChange) > 2 * tolerance, location + " unresolved energy transfer");
    compare(reduced.internalEnergyJoules - source.internalEnergyJoules, 0.5 * energyChange,
            location + " internal energy J", tolerance);
    // Require separation beyond both occupied S04 round-trip error budgets (docs/mixture.md).
    const auto responds = [](const auto& left, const auto& right) {
        return std::abs(left.pressurePascals - right.pressurePascals) > 0.1 ||
               std::abs(left.temperatureKelvin - right.temperatureKelvin) > 2.e-6;
    };
    require(responds(full, source) && responds(reduced, source) && responds(full, reduced),
            location + " S04 response unresolved at 0.1 Pa and 2e-6 K");
}

void distinct(double left, double right, std::string_view where) {
    require(
        std::abs(left - right) > 16 * epsilon,
        std::format("{} | Fe fractions {:.17g}, {:.17g} differ by at most {:.3g}", where, left, right, 16 * epsilon));
}
} // namespace

void checkResponse(const Initialization& control, const Initialization& regular, const Initialization& reduced,
                   const Initialization& seedZero, const Initialization& seedFortyThree) {
    // Fix the sightline before reading composition and locate each free face on its own ray.
    const auto direction = world::normalizeVector({1, 1. / 3, 1. / 7});
    const auto& view = control.sample->matter;
    const auto reference = world::measureSurfaceReference(view);
    if (!reference) {
        throw std::runtime_error(reference.error());
    }
    const auto center = reference->centerOfMassMeters;
    const double nearRadius = boundary(view, center, direction);
    const double farRadius = boundary(view, center, scaleVector(direction, -1));
    // At two shells the outer shell extends inward past half of this radius.
    const std::array planets{&seedZero, &regular, &seedFortyThree};
    for (const double depth : {1., 2 * nearRadius / 3}) {
        std::array<double, 3> front{};
        for (const double side : {1., -1.}) {
            const double radius = side > 0 ? nearRadius : farRadius;
            const auto position = addVectors(center, scaleVector(direction, side * (radius - depth)));
            const auto measured = world::readRadialDepth(view, *reference, position);
            require(measured && *measured, "S08 missing radial depth at an occupied point");
            compare(**measured, depth, "S08 probe depth m", 32 * epsilon * radius);
            const auto point = sample(control, position);
            const auto layer = control.layerByPoint.at(point);
            const bool exposed = depth == 1;
            if (exposed) {
                require(layer + 1 == control.shellCount &&
                            sample(control, addVectors(center, scaleVector(direction, side * radius))) == point,
                        "probe missed the exposed outer tetrahedron");
            } else {
                require(layer + 1 < control.shellCount, "internal probe missed the buried layer");
            }
            std::printf("S08 %s point %zu layer %zu at (%.17g, %.17g, %.17g) m depth %.12g m\n",
                        exposed ? (side > 0 ? "visible" : "far side") : "buried", point, layer, position.coordinateX,
                        position.coordinateY, position.coordinateZ, depth);
            report(control, point);
            require(sample(reduced, position) == point, "half amplitude moved the probe");
            report(reduced, point);
            std::array<double, 3> values{};
            for (std::size_t index = 0; index < planets.size(); ++index) {
                const auto& planet = *planets[index];
                require(sample(planet, position) == point, "seed changed S01 point identity at a fixed position");
                values[index] = report(planet, point);
                for (std::size_t other = 0; other < index; ++other) {
                    distinct(values[index], values[other], "different seeds at one position");
                }
                if (side > 0) {
                    front[index] = values[index];
                } else {
                    distinct(values[index], front[index], "same seed and depth on opposite sides");
                }
            }
            checkSignal(control, regular, reduced, point);
        }
    }
}
} // namespace derivean::engine::test::seededStudy
