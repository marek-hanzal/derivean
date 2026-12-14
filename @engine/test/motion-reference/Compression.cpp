#include "Compression.hpp"
#include "DensitySurface.hpp"
#include "Observation.hpp"
#include "VolumeRule.hpp"
#include "matter-query/fn/ReadMatter.hpp"

namespace derivean::engine::test::motionReference {
namespace {
using Traces = std::array<Observation, 3>;
constexpr std::array axes{&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ};

Traces divergenceFunctional(const world::MaterialFields& fields, std::size_t point) {
    const auto& volume = fields.extents[point];
    const auto& vertices = volume.cornersMeters;
    Traces traces{};
    for (std::size_t axis = 0; axis < axes.size(); ++axis) {
        std::array<double, 4> derivatives;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto first = vertices[(corner + 1) % 4];
            const auto normal = computeCrossProduct(subtractVectors(vertices[(corner + 2) % 4], first),
                                                    subtractVectors(vertices[(corner + 3) % 4], first));
            derivatives[corner] =
                normal.*axes[axis] / computeDotProduct(normal, subtractVectors(vertices[corner], first));
        }
        traces[axis] = observeFunctional(fields, point, derivatives);
    }
    return traces;
}

template <unsigned order>
double gravitationalDivergence(const world::MaterialFields& fields, const Traces& traces,
                               std::span<const DensitySurface> faces) {
    double sum = 0;
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const double ratio = massKilograms(fields, point) / traces.front().kilograms;
        integrateVolume<order>([&](const auto& fractions, double weight) {
            Vector3Double position{};
            Vector3Double dual{};
            for (std::size_t corner = 0; corner < 4; ++corner) {
                position =
                    addVectors(position, scaleVector(fields.extents[point].cornersMeters[corner], fractions[corner]));
                for (std::size_t axis = 0; axis < axes.size(); ++axis) {
                    dual.*axes[axis] += traces[axis].weights[point][corner] * fractions[corner];
                }
            }
            sum += weight * ratio * computeDotProduct(dual, fieldFromSurfaces(faces, position));
        });
    }
    return sum;
}

// Reverse the global order of all three rays of each frustum. The two cuts change, as do the
// diagonals on shared walls. Every interface triangle, layer density and central cell stays fixed.
world::MaterialFields reversedCuts(const world::MaterialFields& original) {
    auto alternate = original;
    const auto triangles = original.extents.size() / (3 * shellCount - 2);
    for (std::size_t point = triangles; point < original.extents.size(); point += 3) {
        const auto& inner = original.extents[point].cornersMeters;
        const auto& outer = original.extents[point + 2].cornersMeters;
        alternate.extents[point].cornersMeters = {inner[2], inner[1], inner[0], outer[3]};
        alternate.extents[point + 1].cornersMeters = {inner[1], inner[0], outer[3], outer[2]};
        alternate.extents[point + 2].cornersMeters = {inner[0], outer[3], outer[2], outer[1]};
        for (std::size_t piece = point; piece < point + 3; ++piece) {
            const double before = materialVolumeCubicMeters(original.extents[piece]);
            compare(materialVolumeCubicMeters(alternate.extents[piece]), before, "recut volume m³", before * 1.e-12);
        }
    }
    return alternate;
}
} // namespace

Compression compareCompression(const world::MatterView& initial, const RadialSolution& solution,
                               std::span<const simulation::thermodynamics::ThermodynamicState> states,
                               std::span<const double> spherePressurePascals) {
    const auto reading = world::readPosition(initial, innerPositionMeters);
    require(reading && reading->material.has_value(), "central probe outside initial volume");
    const auto point = reading->material->point;
    const auto& original = *initial->fields;
    const auto faces = densitySurfaces(original, solution);
    require(point < faces.size() / shellCount, "central probe is not in the inner shell");
    Compression result{};
    result.pressureWeights.resize(states.size());
    const auto measure = [&](std::string_view cuts, const world::MaterialFields& fields) {
        const auto traces = divergenceFunctional(fields, point);
        double pressure = 0;
        double spherePressure = 0;
        for (std::size_t axis = 0; axis < axes.size(); ++axis) {
            pressure += pressureForceNewtons(traces[axis], states).*axes[axis] / traces[axis].kilograms;
            for (std::size_t index = 0; index < spherePressurePascals.size(); ++index) {
                if (cuts == "original") {
                    const double weight =
                        traces[axis].pressureAreasSquareMeters[index].*axes[axis] / traces[axis].kilograms;
                    spherePressure += weight * spherePressurePascals[index];
                    result.pressureWeights[index] += weight;
                }
            }
        }
        const double coarse = gravitationalDivergence<3>(fields, traces, faces);
        const double gravity = gravitationalDivergence<5>(fields, traces, faces);
        std::println("central-count={} point={} cuts={} pressure-s^-2={:.12g} gravity-s^-2={:.12g} "
                     "volume-acceleration-s^-2={:.12g} quadrature-drift-s^-2={:.12g}",
                     fields.extents.size(), point, cuts, pressure, gravity, pressure + gravity, gravity - coarse);
        if (cuts == "original") {
            result.gravityPerSquareSecond = gravity;
            std::println("central pressure sphere-average-s^-2={:.12g} S07-minus-sphere-s^-2={:.12g}", spherePressure,
                         pressure - spherePressure);
        }
        compare(gravity, coarse, "central gravity divergence resolution s^-2", 1.e-8);
    };
    measure("original", original);
    measure("reversed", reversedCuts(original));
    return result;
}
} // namespace derivean::engine::test::motionReference
