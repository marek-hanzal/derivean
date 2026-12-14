#include "ProfileTiming.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>

namespace derivean::engine::test::spatialAccuracy {
namespace {

struct ProfileProbe {
    double pointMetres;
    ProfileInterval interval;
};

constexpr std::size_t probeCount = 4096;
constexpr std::size_t repeatCount = 32;

constexpr auto profileProbes = [] {
    std::array<ProfileProbe, probeCount> probes{};
    for (std::size_t probeIndex = 0; probeIndex < probes.size(); ++probeIndex) {
        const double lowerMetres = double((probeIndex * 1301) % probeCount) / double(probeCount);
        const double widthMetres = double(1 + (probeIndex * 1559) % 1024) / double(probeCount);
        probes[probeIndex] = {lowerMetres, {lowerMetres, std::min(lowerMetres + widthMetres, 1.0)}};
    }
    return probes;
}();

struct ProfileTiming {
    double medianNanosecondsPerQuery;
    double checksum;
};

template <typename Read> ProfileTiming timeOneQueryType(Read read) {
    constexpr std::size_t sampleCount = 5;
    std::array<double, sampleCount> nanosecondsPerQuery{};
    double checksum = 0.0;
    // Keep the untimed pass in the reported checksum so its reads contribute to observable output.
    for (const auto& probe : profileProbes) {
        checksum += read(probe);
    }
    for (auto& sample : nanosecondsPerQuery) {
        const auto started = std::chrono::steady_clock::now();
        for (std::size_t repeat = 0; repeat < repeatCount; ++repeat) {
            for (const auto& probe : profileProbes) {
                checksum += read(probe);
            }
        }
        const auto elapsed = std::chrono::steady_clock::now() - started;
        sample = std::chrono::duration<double, std::nano>(elapsed).count() / double(repeatCount * probeCount);
    }
    std::ranges::sort(nanosecondsPerQuery);
    return {nanosecondsPerQuery[sampleCount / 2], checksum};
}

template <typename Profile>
void printTiming(const char* fixture, const char* representation, const Profile& profile, std::size_t stateBytes) {
    const auto point = timeOneQueryType([&](const ProfileProbe& probe) {
        return readProfileDensity(profile, probe.pointMetres);
    });
    const auto region = timeOneQueryType([&](const ProfileProbe& probe) {
        const auto reading = readProfileRegion(profile, probe.interval);
        return reading.componentMassKilograms + reading.peakDensityKilogramsPerCubicMetre;
    });
    std::printf("S09c profile timing | %s %s | %zu B | point %.2f ns | mass + peak %.2f ns | checksums %.9g %.9g\n",
                fixture, representation, stateBytes, point.medianNanosecondsPerQuery, region.medianNanosecondsPerQuery,
                point.checksum, region.checksum);
}

std::size_t stateBytes(const ProfileConstant& profile) {
    return sizeof(ProfileConstant) + profile.capacity() * sizeof(ProfileConstantCell);
}

} // namespace

void timeProfileQueries(const char* fixture, const ProfileConstant& aligned, const ProfileConstant& uneven,
                        const ProfileLinear& linear, const ProfileHybrid& hybrid) {
    printTiming(fixture, "constant-aligned", aligned, stateBytes(aligned));
    printTiming(fixture, "constant-uneven", uneven, stateBytes(uneven));
    printTiming(fixture, "linear", linear, sizeof(linear));
    printTiming(fixture, "hybrid", hybrid, sizeof(hybrid));
}

} // namespace derivean::engine::test::spatialAccuracy
