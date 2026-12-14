#include "ProfileRepresentation.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::engine::test::spatialAccuracy {
namespace {

double widthMetres(ProfileInterval interval) {
    return interval.upperMetres - interval.lowerMetres;
}

ProfileInterval overlap(ProfileInterval first, ProfileInterval second) {
    return {std::max(first.lowerMetres, second.lowerMetres), std::min(first.upperMetres, second.upperMetres)};
}

double interpolateDensity(ProfileKnot lower, ProfileKnot upper, double coordinateMetres) {
    return std::lerp(lower.densityKilogramsPerCubicMetre, upper.densityKilogramsPerCubicMetre,
                     (coordinateMetres - lower.coordinateMetres) / (upper.coordinateMetres - lower.coordinateMetres));
}

double readLinearDensity(std::span<const ProfileKnot> knots, double coordinateMetres) {
    for (std::size_t upperIndex = 1; upperIndex < knots.size(); ++upperIndex) {
        const auto lower = knots[upperIndex - 1];
        const auto upper = knots[upperIndex];
        if (coordinateMetres >= lower.coordinateMetres && coordinateMetres <= upper.coordinateMetres) {
            return interpolateDensity(lower, upper, coordinateMetres);
        }
    }
    return 0.0;
}

ProfileRegionReading readLinearRegion(std::span<const ProfileKnot> knots, ProfileInterval interval) {
    ProfileRegionReading reading;
    for (std::size_t upperIndex = 1; upperIndex < knots.size(); ++upperIndex) {
        const auto lower = knots[upperIndex - 1];
        const auto upper = knots[upperIndex];
        const auto clipped = overlap(interval, {lower.coordinateMetres, upper.coordinateMetres});
        if (widthMetres(clipped) <= 0.0) {
            continue;
        }
        const double lowerDensity = interpolateDensity(lower, upper, clipped.lowerMetres);
        const double upperDensity = interpolateDensity(lower, upper, clipped.upperMetres);
        reading.componentMassKilograms +=
            std::midpoint(lowerDensity, upperDensity) * widthMetres(clipped) * profileCrossSectionSquareMetres;
        reading.peakDensityKilogramsPerCubicMetre =
            std::max({reading.peakDensityKilogramsPerCubicMetre, lowerDensity, upperDensity});
    }
    return reading;
}

} // namespace

ProfileConstant buildConstantProfile(std::span<const double> boundariesMetres, const ProfileLinear& prescribed) {
    ProfileConstant profile;
    profile.reserve(boundariesMetres.size() - 1);
    for (std::size_t upperIndex = 1; upperIndex < boundariesMetres.size(); ++upperIndex) {
        const ProfileInterval cell{boundariesMetres[upperIndex - 1], boundariesMetres[upperIndex]};
        const auto reading = readProfileRegion(prescribed, cell);
        profile.push_back(
            {cell.upperMetres, reading.componentMassKilograms / (widthMetres(cell) * profileCrossSectionSquareMetres)});
    }
    return profile;
}

double readProfileDensity(const ProfileConstant& profile, double coordinateMetres) {
    // At an internal boundary the cell on the right owns the point.
    if (coordinateMetres >= profileDomain.lowerMetres && coordinateMetres < profileDomain.upperMetres) {
        const auto cell = std::ranges::upper_bound(profile, coordinateMetres, {}, &ProfileConstantCell::upperMetres);
        return cell->densityKilogramsPerCubicMetre;
    }
    return 0.0;
}

double readProfileDensity(const ProfileLinear& profile, double coordinateMetres) {
    return readLinearDensity(profile, coordinateMetres);
}

double readProfileDensity(const ProfileHybrid& profile, double coordinateMetres) {
    if (coordinateMetres < profileDomain.lowerMetres || coordinateMetres > profileDomain.upperMetres) {
        return 0.0;
    }
    const double residual =
        coordinateMetres >= profile.refinedCell.lowerMetres && coordinateMetres < profile.refinedCell.upperMetres
            ? readLinearDensity(profile.localResidual, coordinateMetres)
            : 0.0;
    return profile.backgroundDensityKilogramsPerCubicMetre + residual;
}

ProfileRegionReading readProfileRegion(const ProfileConstant& profile, ProfileInterval interval) {
    ProfileRegionReading reading;
    double lowerMetres = profileDomain.lowerMetres;
    for (const auto& cell : profile) {
        const auto clipped = overlap(interval, {lowerMetres, cell.upperMetres});
        if (widthMetres(clipped) > 0.0) {
            reading.componentMassKilograms +=
                cell.densityKilogramsPerCubicMetre * widthMetres(clipped) * profileCrossSectionSquareMetres;
            reading.peakDensityKilogramsPerCubicMetre =
                std::max(reading.peakDensityKilogramsPerCubicMetre, cell.densityKilogramsPerCubicMetre);
        }
        lowerMetres = cell.upperMetres;
    }
    return reading;
}

ProfileRegionReading readProfileRegion(const ProfileLinear& profile, ProfileInterval interval) {
    return readLinearRegion(profile, interval);
}

ProfileRegionReading readProfileRegion(const ProfileHybrid& profile, ProfileInterval interval) {
    const auto insideDomain = overlap(interval, profileDomain);
    if (widthMetres(insideDomain) <= 0.0) {
        return {};
    }
    auto reading = readLinearRegion(profile.localResidual, overlap(insideDomain, profile.refinedCell));
    reading.componentMassKilograms +=
        profile.backgroundDensityKilogramsPerCubicMetre * widthMetres(insideDomain) * profileCrossSectionSquareMetres;
    reading.peakDensityKilogramsPerCubicMetre += profile.backgroundDensityKilogramsPerCubicMetre;
    return reading;
}

} // namespace derivean::engine::test::spatialAccuracy
