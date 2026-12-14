#include "SimulationTestSupport.hpp"
#include "gravity-kernel/constant/DistantQuadrature.hpp"
#include "gravity/fn/TetrahedronGravity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {
namespace {
using gravity::tetrahedronGravity;
using world::MaterialVolume;
using world::Vector3Double;

// 0 <= z <= y <= x <= 1 m, density 1 kg/m³. Expected values below have G factored out.
constexpr MaterialVolume wedge{{{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {1, 1, 1}}}};
constexpr double massKilograms = 1. / 6;
constexpr double measuredConstant = 6.67430e-11; // NIST CODATA 2022, independent of production wiring.

void check(int& failures, const char* description, Vector3Double positionMeters, double potential,
           Vector3Double acceleration, double potentialTolerance = 2.e-14, double accelerationTolerance = 2.e-14,
           const MaterialVolume& volume = wedge, double sourceMassKilograms = massKilograms) {
    const auto inputs = std::format("{} at ({}, {}, {}) m with {} kg", description, positionMeters.coordinateX,
                                    positionMeters.coordinateY, positionMeters.coordinateZ, sourceMassKilograms);
    const auto actual = tetrahedronGravity(volume, sourceMassKilograms, positionMeters);
    if (!actual) {
        requireSimulationCondition(failures, false, (inputs + " failed: " + actual.error()).c_str());
        return;
    }
    requireSimulationNear(failures, inputs.c_str(), actual->potentialJoulesPerKilogram, potential * measuredConstant,
                          potentialTolerance * measuredConstant, "J/kg");
    const auto vector = actual->accelerationMetersPerSecondSquared;
    const auto component = [&](const char* axis, double value, double expected) {
        requireSimulationNear(failures, (inputs + axis).c_str(), value, expected * measuredConstant,
                              accelerationTolerance * measuredConstant, "m/s²");
    };
    component(" X", vector.coordinateX, acceleration.coordinateX);
    component(" Y", vector.coordinateY, acceleration.coordinateY);
    component(" Z", vector.coordinateZ, acceleration.coordinateZ);
}

void checkBoundaries(int& failures) {
    const double diagonal = std::asinh(std::sqrt(2.)) / std::sqrt(2.);
    const double side = std::asinh(1 / std::sqrt(2.));
    const double vertexSolidAngle = std::numbers::pi / 12;
    const double potential = (vertexSolidAngle - side) / 2;
    const Vector3Double acceleration{vertexSolidAngle, diagonal - side, std::asinh(1.) - diagonal};
    check(failures, "vertex by radial integration", {}, potential, acceleration);
    check(failures, "opposite vertex", {1, 1, 1}, potential,
          {-acceleration.coordinateZ, -acceleration.coordinateY, -acceleration.coordinateX});

    // Independent cone quadrature in docs/gravity-kernel.md, including the near-plane radial integral.
    check(failures, "centroid", {.75, .5, .25}, -.65470303327570245, {.098187100168093483, 0, -.098187100168093483});
    check(failures, "face", {.75, .25, 0}, -.48494167073249544,
          {-.083400262873947056, .41154256634883929, 1.1130242566780719});
    check(failures, "outside face", {.75, .25, -1.e-8}, -.48494165960225311,
          {-.083400261011095114, .41154254916499416, 1.1130242173986331});
    check(failures, "inside face", {.75, .25, 1.e-8}, -.48494168186273762,
          {-.083400264736798874, .41154258353268502, 1.1130241702938057});
    check(failures, "edge extension", {1.5, 0, 0}, -.17455385921786401,
          {-.14919162218727941, .093590224781821288, .043039700909730416});
    check(failures, "exterior", {1.25, -.25, .5}, -.17222781813333154,
          {-.093668404236032496, .13560484162138714, -.053818895192305843});
    for (double offset : {-0x1p-46, 0., 0x1p-46}) {
        check(failures, "diagonal edge", {.5 + offset, .5, .5 - offset}, 2 * potential,
              {.67561681661264428, 0, -.67561681661264428}, 4.e-14, 4.e-12);
        check(failures, "vertex limit", {offset, offset / 2, offset / 4}, potential, acceleration, 4.e-14, 4.e-12);
    }
}

Vector3Double rotateAndTriple(Vector3Double point) {
    const auto [first, second, third] = point;
    return {2 * first - 2 * second + third, first + 2 * second + 2 * third, -2 * first - second + 2 * third};
}

void checkGeometry(int& failures) {
    constexpr MaterialVolume regular{{{{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}}}};
    check(failures, "regular tetrahedron at symmetry center", {},
          2 * std::numbers::pi / 3 - 4 * std::sqrt(2.) * std::asinh(std::sqrt(2.)), {}, 4.e-14, 2.e-14, regular,
          8. / 3);

    constexpr Vector3Double translation{0x1p40, -0x1p41, 0x1p42};
    const auto transform = [translation](Vector3Double corner) {
        return addVectors(rotateAndTriple(corner), translation);
    };
    MaterialVolume transformed;
    std::array order{0, 1, 2, 3};
    do {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            transformed.cornersMeters[corner] = transform(wedge.cornersMeters[order[corner]]);
        }
        // Three times the length, nine times the mass. Acceleration rotates at constant magnitude.
        const auto description = std::format("translated rotation {}{}{}{}", order[0], order[1], order[2], order[3]);
        check(failures, description.c_str(), transform({1.25, -.25, .5}), -3 * .17222781813333154,
              scaleVector(rotateAndTriple({-.093668404236032496, .13560484162138714, -.053818895192305843}), 1. / 3),
              4.e-14, 4.e-14, transformed, 9 * massKilograms);
    } while (std::ranges::next_permutation(order).found);

    // Keep the mass fixed as the thickness falls. The vertex limit follows from the same
    // radial coordinates as the full wedge, now with 0 <= z/x <= thickness * y/x.
    constexpr double thickness = 0x1p-40;
    const double diagonal = 1 / std::sqrt(2.);
    const double second = std::asinh(1.) - diagonal;
    const Vector3Double acceleration{1 - diagonal, second, thickness * second / 2};
    auto thin = wedge;
    thin.cornersMeters.back().coordinateZ = thickness;
    check(failures, "thin source", {}, .5 - diagonal, acceleration, 2.e-14, 2.e-14, thin);
    for (auto& corner : thin.cornersMeters) {
        corner = rotateAndTriple(corner);
    }
    const std::array input{world::MaterialPointInput{thin, {{1, massKilograms}}, 0, {}}};
    const auto fields = world::assembleMaterialFields(input, 1);
    requireSimulationCondition(failures, fields.has_value(), "S01 accepts the rotated thin wedge");
    if (fields) {
        check(failures, "tilted thin source", {}, (.5 - diagonal) / 3,
              scaleVector(rotateAndTriple(acceleration), 1. / 27), 2.e-14, 2.e-14, (*fields)->extents.front());
    }
}

// Independent projected triangles at 65 and 95 decimal digits. See docs/gravity-kernel.md.
void checkThinFaces(int& failures) {
    const auto probe = [&](double thickness, Vector3Double shift, Vector3Double position, double potential,
                           Vector3Double acceleration) {
        auto source = wedge;
        source.cornersMeters.back().coordinateZ = thickness;
        for (auto& corner : source.cornersMeters) {
            corner = subtractVectors(corner, shift);
        }
        const auto description = std::format("thin face at thickness {} m", thickness);
        const double tolerance = thickness == 0x1p-18 ? 1.e-9 : 1.e-13;
        check(failures, description.c_str(), position, potential, acceleration, tolerance, tolerance, source);
        for (auto& corner : source.cornersMeters) {
            corner = rotateAndTriple(corner);
        }
        for (unsigned order = 0; order < 4; ++order) {
            const auto rotation = std::format("{} rotated with first vertex {}", description, order);
            check(failures, rotation.c_str(), rotateAndTriple(position), potential / 3,
                  scaleVector(rotateAndTriple(acceleration), 1. / 27), tolerance / 3, tolerance / 3, source);
            std::ranges::rotate(source.cornersMeters, source.cornersMeters.begin() + 1);
        }
    };
    probe(0x1p-18, {}, {1, .5, 0x1p-20}, -.69978101887894606,
          {-13.740164808514685, .55356647023830974, 1.0558385356737612e-6});
    // This thinner wedge exercises the kernel beyond S01's accepted shape range.
    probe(0x1p-44, {}, {1, .5, 0x1p-46}, -.69978176789356938,
          {-31.761991503116512, .55356946629233506, 1.5733390520503304e-14});
    check(failures, "thin edge exterior", {1 + 1.e-10, .3, 0}, -.55731956677024319,
          {-8.2896127179911616, .82755662866819701, .94193607176849969}, 1.e-9, 1.e-9,
          MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {1, 1, 0x1p-18}}}});
    check(failures, "S01 thin edge at translated X", {1.e-20, .3, 0}, -.55732010689083644,
          {-18.271014332534193, .82756022640605587, .94247632400265413}, 1.e-13, 1.e-13,
          MaterialVolume{{{{-1, 0, 0}, {0, 0, 0}, {0, 1, 0}, {0, 1, 0x1p-42}}}});
    // Center the projected edge first so 10^-20 m survives rotation and binary64 storage.
    probe(0x1p-18, {1, .5, 0}, {-1.e-10, 0, 0}, -.69978027117026353,
          {-13.046935274161282, .55356347647511273, 1.5713630225128181});
    probe(0x1p-42, {1, .5, 0}, {-1.e-20, 0, 0}, -.69978176789349134,
          {-29.682549823267976, .55356946629202253, 1.5707978438017696});
    probe(0x1p-44, {1, .5, 0}, {1.e-20, 0, 0}, -.69978176789355828,
          {-31.068843769881806, .55356946629229042, 1.5707907465257442});
}

void checkDistantField(int& failures) {
    const double transition = .75 + std::sqrt(350.);
    for (double offset : {-1.e-11, 1.e-11}) {
        check(failures, "distance switch", {transition + offset, .5, .25}, -.0089085360588681446,
              {-.00047616219538922311, 9.9761079237982666e-8, 4.9404616396874662e-8}, 8.e-14, 8.e-15);
    }
    check(failures, "distant finite volume", {35, -25, 19}, -.0035737517649176492,
          {-5.6277052321510511e-5, 4.1901294013596622e-5, -3.0808588240215056e-5}, 2.e-16, 4.e-18);
    check(failures, "distant centroid sensitivity", {1.5e9, -2.e9, 3.e9}, -4.2678959980080782e-11,
          {-4.1979304882267761e-21, 5.5972406551669655e-21, -8.3958609799518279e-21}, 2.e-24, 4.e-34);

    // Homogeneous degree eight spans all lower degrees because the four coordinates sum to one.
    constexpr std::array factorial{1., 1., 2., 6., 24., 120., 720., 5040., 40320.};
    for (int first = 0; first <= 8; ++first) {
        for (int second = 0; second <= 8 - first; ++second) {
            for (int third = 0; third <= 8 - first - second; ++third) {
                const int fourth = 8 - first - second - third;
                const double expected =
                    6 * factorial[first] * factorial[second] * factorial[third] * factorial[fourth] / 39916800.;
                double actual = 0;
                for (const auto& point : gravity::kernel::distantQuadrature) {
                    const auto& coordinates = point.barycentric;
                    actual += point.massFraction * std::pow(coordinates[0], first) * std::pow(coordinates[1], second) *
                              std::pow(coordinates[2], third) * std::pow(coordinates[3], fourth);
                }
                const auto powers = std::format("barycentric powers {} {} {} {}", first, second, third, fourth);
                requireSimulationNear(failures, powers.c_str(), actual, expected, 5.e-15 * expected, "dimensionless");
            }
        }
    }
}

void checkScaleRange(int& failures) {
    constexpr double sideMeters = 1.e-100;
    constexpr double tinyMassKilograms = 1.e-310;
    auto tiny = wedge;
    for (auto& corner : tiny.cornersMeters) {
        corner = scaleVector(corner, sideMeters);
    }
    const double potentialFactor = tinyMassKilograms / sideMeters / massKilograms;
    const double accelerationFactor = potentialFactor / sideMeters;
    check(failures, "subnormal mass with normal results", {}, -.19833978033162947 * potentialFactor,
          world::scaleVector({.26179938779914946, .15201804101434538, .070876597542789285}, accelerationFactor),
          2.e-14 * potentialFactor, 2.e-14 * accelerationFactor, tiny, tinyMassKilograms);
    check(failures, "distance squared exceeds binary64", {1.e200, 0, 0}, -1.e30, {-1.e-170, 0, 0}, 2.e16, 2.e-184,
          wedge, 1.e230);
}

void checkRejections(int& failures) {
    const auto reject = [&](const char* description, const MaterialVolume& volume, double mass, Vector3Double probe) {
        const auto sample = tetrahedronGravity(volume, mass, probe);
        requireSimulationCondition(failures, !sample && !sample.error().empty(), description);
    };
    constexpr double infinity = std::numeric_limits<double>::infinity();
    reject("zero mass", wedge, 0., {});
    reject("negative mass", wedge, -1., {});
    reject("infinite mass", wedge, infinity, {});
    reject("undefined position", wedge, 1., {std::numeric_limits<double>::quiet_NaN(), 0, 0});
    reject("unrepresentable acceleration", wedge, 1., {1.e200, 1.e200, 1.e200});
    auto invalid = wedge;
    invalid.cornersMeters.back().coordinateZ = 0;
    reject("coincident vertices", invalid, 1., {});
    invalid.cornersMeters.back() = {0, 1, 0};
    reject("coplanar vertices", invalid, 1., {});
    invalid.cornersMeters.back().coordinateZ = infinity;
    reject("non-finite corner", invalid, 1., {});
}
} // namespace

int runGravityKernelTests() {
    int failures = 0;
    checkBoundaries(failures);
    checkGeometry(failures);
    checkThinFaces(failures);
    checkDistantField(failures);
    checkScaleRange(failures);
    checkRejections(failures);
    return failures;
}
} // namespace derivean::simulation::test
