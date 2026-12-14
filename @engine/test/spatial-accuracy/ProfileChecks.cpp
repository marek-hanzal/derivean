// This 257-line suite keeps the prescribed-profile checks with their common fixture and analytic reference.
#include "ProfileChecks.hpp"

#include "ProfileRepresentation.hpp"
#include "ProfileTiming.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <optional>
#include <utility>

namespace derivean::engine::test::spatialAccuracy {
namespace {

struct TriangleFixture {
    const char* name;
    ProfileInterval support;
    double peakMetres;
    ProfileInterval refinedCell;
};

constexpr double peakDensity = 2.0;
constexpr double thresholdDensity = 1.0;
// The fixtures have metre-scale coordinates and fewer than ten arithmetic segments.
constexpr double roundingTolerance = 1.0e-12;

double referenceDensity(const TriangleFixture& fixture, double coordinateMetres) {
    const double fromLeft =
        (coordinateMetres - fixture.support.lowerMetres) / (fixture.peakMetres - fixture.support.lowerMetres);
    const double fromRight =
        (fixture.support.upperMetres - coordinateMetres) / (fixture.support.upperMetres - fixture.peakMetres);
    return peakDensity * std::max(0.0, std::min(fromLeft, fromRight));
}

double referenceMassBefore(const TriangleFixture& fixture, double coordinateMetres) {
    // Triangle similarity gives the ratio of partial area to full area as the square of the height ratio.
    const double densityRatio = referenceDensity(fixture, coordinateMetres) / peakDensity;
    if (coordinateMetres <= fixture.peakMetres) {
        return (fixture.peakMetres - fixture.support.lowerMetres) * densityRatio * densityRatio *
               (peakDensity * 0.5 * profileCrossSectionSquareMetres);
    }
    const double remainingWidth = (fixture.support.upperMetres - fixture.peakMetres) * densityRatio * densityRatio;
    return (fixture.support.upperMetres - fixture.support.lowerMetres - remainingWidth) *
           (peakDensity * 0.5 * profileCrossSectionSquareMetres);
}

double referenceMass(const TriangleFixture& fixture, ProfileInterval interval) {
    return referenceMassBefore(fixture, interval.upperMetres) - referenceMassBefore(fixture, interval.lowerMetres);
}

struct ProfileAssertions {
    const TriangleFixture& fixture;
    bool passed = true;

    void near(const char* variant, const char* quantity, const char* unit, ProfileInterval interval, double actual,
              double expected) {
        if (std::abs(actual - expected) <= roundingTolerance) {
            return;
        }
        passed = false;
        std::fprintf(stderr,
                     "S09c profile failed | %s %s %s over [%.17g, %.17g] m | actual %.17g expected %.17g %s | "
                     "tolerance %.3g %s\n",
                     fixture.name, variant, quantity, interval.lowerMetres, interval.upperMetres, actual, expected,
                     unit, roundingTolerance, unit);
    }
};

enum class ThresholdDecision { Excluded, Exceeded, Unknown };

ThresholdDecision decideThreshold(double threshold, double lowerBoundOnPeak, std::optional<double> upperBoundOnPeak) {
    if (lowerBoundOnPeak > threshold) {
        return ThresholdDecision::Exceeded;
    }
    if (upperBoundOnPeak && *upperBoundOnPeak <= threshold) {
        return ThresholdDecision::Excluded;
    }
    return ThresholdDecision::Unknown;
}

void checkSparseEvidence(ProfileAssertions& checks, const ProfileLinear& prescribed) {
    const ProfileLinear knownZero{{{0.0, 0.0}, {0.25, 0.0}, {0.5, 0.0}, {0.75, 0.0}, {1.0, 0.0}}};
    double sampledMaximum = 0.0;
    for (const auto& sample : knownZero) {
        const double observed = readProfileDensity(prescribed, sample.coordinateMetres);
        checks.near("samples", "density", "kg/m^3", {sample.coordinateMetres, sample.coordinateMetres}, observed,
                    readProfileDensity(knownZero, sample.coordinateMetres));
        sampledMaximum = std::max(sampledMaximum, observed);
    }
    const double zeroMaximum = readProfileRegion(knownZero, profileDomain).peakDensityKilogramsPerCubicMetre;
    const double prescribedMaximum = readProfileRegion(prescribed, profileDomain).peakDensityKilogramsPerCubicMetre;
    if (decideThreshold(thresholdDensity, zeroMaximum, zeroMaximum) != ThresholdDecision::Excluded ||
        decideThreshold(thresholdDensity, prescribedMaximum, prescribedMaximum) != ThresholdDecision::Exceeded ||
        decideThreshold(thresholdDensity, sampledMaximum, std::nullopt) != ThresholdDecision::Unknown ||
        decideThreshold(peakDensity, prescribedMaximum, prescribedMaximum) != ThresholdDecision::Excluded) {
        std::fprintf(stderr,
                     "S09c profile failed | %s strict threshold %.2f kg/m^3 over [0, 1] m | expected known zero "
                     "excluded (peak %.17g), known triangle exceeded (peak %.17g), sparse unknown (max %.17g), "
                     "equality at %.17g excluded\n",
                     checks.fixture.name, thresholdDensity, zeroMaximum, prescribedMaximum, sampledMaximum,
                     peakDensity);
        checks.passed = false;
    } else {
        std::printf("S09c profile evidence | %s | samples 0 0 0 0 0 kg/m^3 | >1 kg/m^3: known-zero excluded, "
                    "known-triangle exceeded, five-samples unknown\n",
                    checks.fixture.name);
    }
}

constexpr std::array<double, 8> queryPartition{0.0, 0.233, 0.319, 0.377, 0.447, 0.613, 0.631, 1.0};

template <typename Profile>
void checkPartition(ProfileAssertions& checks, const char* name, const Profile& profile, bool exact) {
    double massKilograms = 0.0;
    for (std::size_t upperIndex = 1; upperIndex < queryPartition.size(); ++upperIndex) {
        const ProfileInterval interval{queryPartition[upperIndex - 1], queryPartition[upperIndex]};
        const auto reading = readProfileRegion(profile, interval);
        massKilograms += reading.componentMassKilograms;
        if (exact) {
            const double peakMetres = std::clamp(checks.fixture.peakMetres, interval.lowerMetres, interval.upperMetres);
            checks.near(name, "partition peak", "kg/m^3", interval, reading.peakDensityKilogramsPerCubicMetre,
                        referenceDensity(checks.fixture, peakMetres));
            checks.near(name, "partition mass", "kg", interval, reading.componentMassKilograms,
                        referenceMass(checks.fixture, interval));
            checks.near(name, "point density", "kg/m^3", {interval.upperMetres, interval.upperMetres},
                        readProfileDensity(profile, interval.upperMetres),
                        referenceDensity(checks.fixture, interval.upperMetres));
        }
    }
    checks.near(name, "sum of partition masses", "kg", profileDomain, massKilograms, 0.1);
}

template <typename Profile>
void checkQueries(ProfileAssertions& checks, const char* name, const Profile& profile, double expectedPeak,
                  double expectedSupportMass, double expectedCropMass, bool exact) {
    const auto& fixture = checks.fixture;
    const ProfileInterval crop{fixture.peakMetres - 0.021, fixture.peakMetres + 0.024};
    const auto total = readProfileRegion(profile, profileDomain);
    const auto support = readProfileRegion(profile, fixture.support);
    const auto cropped = readProfileRegion(profile, crop);

    checks.near(name, "integral mass", "kg", profileDomain, total.componentMassKilograms, 0.1);
    checks.near(name, "peak", "kg/m^3", profileDomain, total.peakDensityKilogramsPerCubicMetre, expectedPeak);
    checks.near(name, "support mass", "kg", fixture.support, support.componentMassKilograms, expectedSupportMass);
    checks.near(name, "cropped mass", "kg", crop, cropped.componentMassKilograms, expectedCropMass);
    const ProfileInterval peakPoint{fixture.peakMetres, fixture.peakMetres};
    const auto peakPointReading = readProfileRegion(profile, peakPoint);
    checks.near(name, "point interval peak", "kg/m^3", peakPoint, peakPointReading.peakDensityKilogramsPerCubicMetre,
                readProfileDensity(profile, fixture.peakMetres));
    checks.near(name, "point interval mass", "kg", peakPoint, peakPointReading.componentMassKilograms, 0.0);
    checkPartition(checks, name, profile, exact);
    std::printf("S09c profile accuracy | %s %s | mass %.12f kg | peak %.12f kg/m^3 | density at %.2f m %.12f kg/m^3 "
                "| mass outside support %.12f kg | crop mass error %+.12f kg\n",
                fixture.name, name, total.componentMassKilograms, total.peakDensityKilogramsPerCubicMetre,
                fixture.peakMetres, readProfileDensity(profile, fixture.peakMetres),
                total.componentMassKilograms - support.componentMassKilograms,
                cropped.componentMassKilograms - referenceMass(fixture, crop));
}

void checkConstantErrors(ProfileAssertions& checks, const char* name, const ProfileConstant& profile,
                         double expectedLargestDensityError) {
    const auto& fixture = checks.fixture;
    double largestDensityError = 0.0;
    double sourceErrorBound = 0.0;
    double lowerMetres = profileDomain.lowerMetres;
    const double sourceSlopeBound = peakDensity / std::min(fixture.peakMetres - fixture.support.lowerMetres,
                                                           fixture.support.upperMetres - fixture.peakMetres);
    for (const auto& cell : profile) {
        const ProfileInterval interval{lowerMetres, cell.upperMetres};
        const auto cellReading = readProfileRegion(profile, interval);
        checks.near(name, "stored cell mass", "kg", interval, cellReading.componentMassKilograms,
                    referenceMass(fixture, interval));
        checks.near(name, "density on right side of boundary", "kg/m^3", {lowerMetres, lowerMetres},
                    readProfileDensity(profile, lowerMetres), cell.densityKilogramsPerCubicMetre);
        const double nearestPeak = std::clamp(fixture.peakMetres, lowerMetres, cell.upperMetres);
        for (const double coordinateMetres : {lowerMetres, nearestPeak, cell.upperMetres}) {
            largestDensityError = std::max(largestDensityError, std::abs(cell.densityKilogramsPerCubicMetre -
                                                                         referenceDensity(fixture, coordinateMetres)));
        }
        if (cell.upperMetres > fixture.support.lowerMetres && lowerMetres < fixture.support.upperMetres) {
            // The mean distance from any point to points in the cell is at most half the cell width.
            sourceErrorBound = std::max(sourceErrorBound, sourceSlopeBound * (cell.upperMetres - lowerMetres) * 0.5);
        }
        lowerMetres = cell.upperMetres;
    }
    checks.near(name, "largest point error", "kg/m^3", profileDomain, largestDensityError, expectedLargestDensityError);
    if (largestDensityError > sourceErrorBound + roundingTolerance) {
        std::fprintf(stderr, "S09c profile failed | %s %s | measured error %.17g exceeds source bound %.17g kg/m^3\n",
                     fixture.name, name, largestDensityError, sourceErrorBound);
        checks.passed = false;
    }
    std::printf(
        "S09c profile point error | %s %s | exact supremum %.12f kg/m^3 | bound from known slope %.12f kg/m^3\n",
        fixture.name, name, largestDensityError, sourceErrorBound);
}

bool checkTriangle(const TriangleFixture& fixture) {
    const std::array<ProfileKnot, 3> residual{
        {{fixture.support.lowerMetres, 0.0}, {fixture.peakMetres, peakDensity}, {fixture.support.upperMetres, 0.0}}};
    const ProfileLinear linear{{{0.0, 0.0}, residual[0], residual[1], residual[2], {1.0, 0.0}}};
    const ProfileHybrid hybrid{fixture.refinedCell, 0.0, residual};
    const std::array alignedBoundaries{0.0,
                                       fixture.support.lowerMetres,
                                       std::lerp(fixture.support.lowerMetres, fixture.peakMetres, 0.25),
                                       std::lerp(fixture.support.lowerMetres, fixture.peakMetres, 0.50),
                                       std::lerp(fixture.support.lowerMetres, fixture.peakMetres, 0.75),
                                       fixture.peakMetres,
                                       std::lerp(fixture.peakMetres, fixture.support.upperMetres, 0.25),
                                       std::lerp(fixture.peakMetres, fixture.support.upperMetres, 0.50),
                                       std::lerp(fixture.peakMetres, fixture.support.upperMetres, 0.75),
                                       fixture.support.upperMetres,
                                       1.0};
    const double start = fixture.support.lowerMetres;
    const std::array unevenBoundaries{0.0,           start - 0.09,  start - 0.02,  start + 0.017, start + 0.039,
                                      start + 0.066, start + 0.102, start + 0.235, 0.88,          1.0};
    const auto aligned = buildConstantProfile(alignedBoundaries, linear);
    const auto uneven = buildConstantProfile(unevenBoundaries, linear);

    ProfileAssertions checks{fixture};
    checkSparseEvidence(checks, linear);
    checkQueries(checks, "constant-aligned", aligned, 1.75, 0.1, 0.06875, false);

    // In the original fixture these cells are [0.3125, 0.325] m and [0.3625, 0.375] m.
    const std::array boundaryChecks{
        std::pair{ProfileInterval{alignedBoundaries[2], alignedBoundaries[3]}, ProfileRegionReading{0.009375, 1.25}},
        std::pair{ProfileInterval{alignedBoundaries[6], alignedBoundaries[7]}, ProfileRegionReading{0.015625, 1.75}},
        std::pair{ProfileInterval{alignedBoundaries[3], alignedBoundaries[3]}, ProfileRegionReading{0.0, 1.25}},
        std::pair{ProfileInterval{alignedBoundaries[6], alignedBoundaries[6]}, ProfileRegionReading{0.0, 1.75}}};
    for (const auto& [interval, expected] : boundaryChecks) {
        const auto reading = readProfileRegion(aligned, interval);
        checks.near("constant-aligned", "closed boundary peak", "kg/m^3", interval,
                    reading.peakDensityKilogramsPerCubicMetre, expected.peakDensityKilogramsPerCubicMetre);
        checks.near("constant-aligned", "closed boundary mass", "kg", interval, reading.componentMassKilograms,
                    expected.componentMassKilograms);
    }
    // The uneven expectations integrate the overlapping fractions of the exact cell means.
    checkQueries(checks, "constant-uneven", uneven, 1.7207407407407407, 0.09559123123123123, 0.06279777777777777,
                 false);
    checkQueries(checks, "linear", linear, 2.0, 0.1, 0.06966, true);
    checkQueries(checks, "hybrid", hybrid, 2.0, 0.1, 0.06966, true);
    checkConstantErrors(checks, "constant-aligned", aligned, 0.25);
    checkConstantErrors(checks, "constant-uneven", uneven, 0.7177777777777777);
    timeProfileQueries(fixture.name, aligned, uneven, linear, hybrid);
    return checks.passed;
}

} // namespace

bool checkSpatialProfile() {
    const bool originalPassed = checkTriangle({"original", {0.30, 0.40}, 0.35, {0.25, 0.50}});
    const bool shiftedPassed = checkTriangle({"shifted", {0.57, 0.67}, 0.62, {0.50, 0.75}});
    return originalPassed && shiftedPassed;
}

} // namespace derivean::engine::test::spatialAccuracy
