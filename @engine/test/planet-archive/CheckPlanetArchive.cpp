#include "CheckPlanetArchive.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/ExactTime.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <bit>
#include <boost/crc.hpp>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <utility>

namespace derivean::engine::test {
namespace {

using namespace planetArchive;
namespace clock = simulation::time;

void require(bool condition, const char* reason) {
    if (!condition) {
        throw std::runtime_error(reason);
    }
}

template <typename Value> Value requireValue(std::expected<Value, std::string> result) {
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return std::move(*result);
}

Archive sample() {
    constexpr double traceKilograms = std::numeric_limits<double>::denorm_min();
    const world::MaterialVolume lower{{world::Vector3Double{-0.0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    const world::MaterialVolume upper{{world::Vector3Double{0, 0, 9}, {1, 0, 9}, {0, 1, 9}, {0, 0, 10}}};
    using enum world::MaterialFieldQuantity;
    const std::array points{world::MaterialPointInput{lower, {{2, traceKilograms}, {7, 900}}, -123.5, {1, -2, 3}},
                            world::MaterialPointInput{upper,
                                                      {{1, -0.0}, {5, 800}},
                                                      200.25,
                                                      {-4, 5, -0.0},
                                                      {{componentMass, 5, {48, -0.0, 0}},
                                                       {internalEnergy, 0, {0, 12, 0}},
                                                       {momentumX, 0, {0, 0, 2}},
                                                       {momentumY, 0, {0, -3, 0}},
                                                       {momentumZ, 0, {-4, 0, 0}}}}};
    return {{12, 0, 1, 2, -0.0},
            requireValue(world::assembleMaterialFields(points, 1)),
            clock::deepTimeBoundary(0, 16).value(),
            {0, 3},
            {}};
}

bool sameBits(double first, double second) {
    return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
}

void checkMaterial(const world::MaterialFields& expected, const world::MaterialFields& actual) {
    require(expected.revision == actual.revision && expected.componentOffsets == actual.componentOffsets &&
                expected.components == actual.components && expected.extents.size() == actual.extents.size() &&
                expected.internalEnergyJoules.size() == actual.internalEnergyJoules.size() &&
                expected.momentumKilogramMetersPerSecond.size() == actual.momentumKilogramMetersPerSecond.size() &&
                expected.fieldGradientRanges.size() == actual.fieldGradientRanges.size() &&
                expected.fieldGradients.size() == actual.fieldGradients.size(),
            "material revision, dimensions or ordered composition changed");
    for (std::size_t component = 0; component < expected.components.size(); ++component) {
        require(sameBits(expected.components[component].kilograms, actual.components[component].kilograms),
                "component mass bits changed");
    }
    const auto compareVector = [](const auto& first, const auto& second) {
        return sameBits(first.coordinateX, second.coordinateX) && sameBits(first.coordinateY, second.coordinateY) &&
               sameBits(first.coordinateZ, second.coordinateZ);
    };
    for (std::size_t point = 0; point < expected.extents.size(); ++point) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            require(compareVector(expected.extents[point].cornersMeters[corner],
                                  actual.extents[point].cornersMeters[corner]),
                    "tetrahedron coordinates or corner order changed");
        }
        require(sameBits(expected.internalEnergyJoules[point], actual.internalEnergyJoules[point]) &&
                    compareVector(expected.momentumKilogramMetersPerSecond[point],
                                  actual.momentumKilogramMetersPerSecond[point]),
                "energy or momentum bits changed");
    }
    for (std::size_t range = 0; range < expected.fieldGradientRanges.size(); ++range) {
        const auto& [expectedPoint, expectedOffset, expectedCount] = expected.fieldGradientRanges[range];
        const auto& [actualPoint, actualOffset, actualCount] = actual.fieldGradientRanges[range];
        require(expectedPoint == actualPoint && expectedOffset == actualOffset && expectedCount == actualCount,
                "affine field range changed");
    }
    for (std::size_t gradient = 0; gradient < expected.fieldGradients.size(); ++gradient) {
        const auto& [expectedQuantity, expectedComponent, expectedDerivative] = expected.fieldGradients[gradient];
        const auto& [actualQuantity, actualComponent, actualDerivative] = actual.fieldGradients[gradient];
        require(expectedQuantity == actualQuantity && expectedComponent == actualComponent &&
                    compareVector(expectedDerivative, actualDerivative),
                "affine field reference or coefficient bits changed");
    }
    const auto peak = requireValue(world::sampleMaterialField(actual, 1, {1, 0, 9}));
    const auto center = requireValue(world::sampleMaterialField(actual, 1, {0.25, 0.25, 9.25}));
    // The upper tetrahedron has volume 1/6 m³ and 800 kg. Its X derivative adds 48 * 3/4 kg/m³ at the peak.
    require(center.densityKilogramsPerCubicMeter == 4800 && peak.densityKilogramsPerCubicMeter == 4836,
            "restored 1/6 m³ affine tetrahedron: expected 4800 kg/m³ at the centroid and 4836 kg/m³ at the peak");
}

void writeUnsigned(std::vector<std::byte>& bytes, std::size_t offset, std::uint64_t integer, std::size_t length) {
    for (std::size_t index = 0; index < length; ++index) {
        bytes.at(offset + index) = static_cast<std::byte>((integer >> (8u * index)) & 0xFFu);
    }
}

void seal(std::vector<std::byte>& bytes) {
    const auto offset = bytes.size() - 4;
    boost::crc_32_type checksum;
    checksum.process_bytes(bytes.data(), offset);
    writeUnsigned(bytes, offset, checksum.checksum(), 4);
}

void checkRejection(const std::vector<std::byte>& original) {
    for (std::size_t count = 0; count < original.size(); ++count) {
        require(!decodeArchive(std::span(original).first(count)), "truncated archive accepted");
    }
    auto extra = original;
    extra.push_back(std::byte{0});
    require(!decodeArchive(extra), "extra archive byte accepted");
    auto corrupted = original;
    corrupted.at(120) ^= std::byte{0x80};
    require(!decodeArchive(corrupted), "unchecked corruption accepted");

    // Version 2 offsets for the sample's one-byte numerator and denominator.
    struct Fault {
        std::size_t offset;
        std::uint64_t value;
        std::size_t length;
        const char* reason;
    };

    const std::array faults{
        Fault{8, 1, 4, "legacy file version accepted"},
        Fault{20, 1, 4, "legacy physics version accepted"},
        Fault{20, 2, 4, "static production physics graph accepted for motion"},
        Fault{52, 0x4000000000000000, 8, "mixing amplitude 2 accepted"},
        Fault{60, 2, 1, "invalid mode tag accepted"},
        Fault{61, 1, 8, "step 1 accepted with step 0 time"},
        Fault{77, 0, 4, "missing numerator accepted"},
        Fault{86, 0, 1, "zero denominator accepted"},
        Fault{95, 0xFFFFFFFF, 4, "impossible material allocation accepted"},
        Fault{103, 1, 4, "missing graph continuation accepted"},
        Fault{107, 0xFFFFFFFF, 4, "impossible gradient allocation accepted"},
        Fault{115, 0, 4, "empty material range accepted"},
        Fault{119, 7, 4, "out-of-range gradient count accepted"},
        Fault{123, 0x7FF8000000000000, 8, "non-finite coordinate accepted"},
        Fault{147, 0, 8, "zero-volume geometry accepted"},
        Fault{403, 2, 4, "duplicate component identifier accepted"},
        Fault{395, 0xBFF0000000000000, 8, "negative component mass accepted"},
        Fault{439, 5, 1, "unknown affine field quantity accepted"},
        Fault{440, 2, 4, "gradient reference to an absent component accepted"},
        Fault{444, 0, 8, "redundant zero gradient accepted"},
        Fault{444, std::bit_cast<std::uint64_t>(-1000000.0), 8, "negative reconstructed component density accepted"},
        Fault{468, 2, 1, "duplicate affine field quantity accepted"},
        Fault{469, 5, 4, "component key on internal energy accepted"},
    };
    for (const auto& fault : faults) {
        auto malformed = original;
        writeUnsigned(malformed, fault.offset, fault.value, fault.length);
        seal(malformed);
        require(!decodeArchive(malformed), fault.reason);
    }
    auto legacy = original;
    writeUnsigned(legacy, 8, 1, 4);
    writeUnsigned(legacy, 20, 1, 4);
    seal(legacy);
    const auto result = decodeArchive(legacy);
    require(!result && result.error() == "Unsupported planet archive version",
            "v1 rejection was reported as a payload or physics error");
}

void checkTimeAndGraph(Archive archive) {
    const auto end = clock::deepTimeBoundary(16, 16).value();
    archive.time = end;
    const auto deep = requireValue(encodeArchive(archive));
    auto day = clock::enterDayTime(end).value();
    archive.time = day;
    const auto firstDay = requireValue(encodeArchive(archive));
    require(deep != firstDay && requireValue(decodeArchive(deep)).time == end &&
                requireValue(decodeArchive(firstDay)).time == day,
            "equal-age mode boundary collapsed");
    for (int interval = 0; interval < 37; ++interval) {
        day = clock::prepareDayTimeSample(day, clock::ExactSeconds{1, 128}).value().after;
    }
    archive.time = day;
    require(requireValue(decodeArchive(requireValue(encodeArchive(archive)))).time == day,
            "fractional Day Time instant rounded");

    const auto largeDenominator = boost::multiprecision::cpp_int{1} << (8 * 4200);
    const auto largeInstant = clock::prepareDayTimeSample(day, clock::ExactSeconds{1, largeDenominator}).value().after;
    archive.time = largeInstant;
    const auto largeRestored = requireValue(decodeArchive(requireValue(encodeArchive(archive)))).time;
    require(largeRestored == largeInstant && largeRestored.elapsedSeconds > day.elapsedSeconds,
            "large exact-time rational lost an accepted interval");
    archive.time = day;

    const GraphSchema control{0x4152434849564554, 3};
    require(appendExactSeconds(archive.continuation, end.elapsedSeconds).has_value(),
            "cannot encode control timestamp");
    const auto fixture = requireValue(encodeArchive(archive, control));
    require(!decodeArchive(fixture) && !decodeArchive(fixture, {control.identity, control.version + 1}) &&
                !decodeArchive(fixture, {control.identity + 1, control.version}) && !encodeArchive(archive),
            "graph identity or version mismatch accepted");
    const auto loaded = requireValue(decodeArchive(fixture, control));
    std::span<const std::byte> continuation = loaded.continuation;
    require(loaded.time == day && requireValue(takeExactSeconds(continuation)) == end.elapsedSeconds &&
                continuation.empty(),
            "control continuation or clock changed");
}

} // namespace

bool checkPlanetArchive() try {
    const auto original = sample();
    const auto bytes = requireValue(encodeArchive(original));
    const auto loaded = requireValue(decodeArchive(bytes));
    require(loaded.metadata == original.metadata && loaded.time == original.time &&
                sameBits(loaded.metadata.mixingAmplitude, original.metadata.mixingAmplitude) &&
                loaded.layerByPoint == original.layerByPoint,
            "metadata, step-zero clock or layer relation changed");
    checkMaterial(*original.matter, *loaded.matter);
    require(requireValue(encodeArchive(loaded)) == bytes, "planet archive is not byte-stable");
    checkRejection(bytes);
    checkTimeAndGraph(original);
    std::puts("S09g | planet archive v2 PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09g | planet archive v2 FAILED: %s\n", failure.what());
    return false;
}

} // namespace derivean::engine::test
