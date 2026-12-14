#pragma once

#include <array>
#include <span>
#include <vector>

namespace derivean::engine::test::spatialAccuracy {

struct ProfileInterval {
    double lowerMetres;
    double upperMetres;
};

// A closed query includes both one-sided densities at a touched boundary. Only positive widths contribute mass.
struct ProfileRegionReading {
    double componentMassKilograms = 0.0;
    double peakDensityKilogramsPerCubicMetre = 0.0;
};

struct ProfileConstantCell {
    double upperMetres;
    double densityKilogramsPerCubicMetre;
};

struct ProfileKnot {
    double coordinateMetres;
    double densityKilogramsPerCubicMetre;
};

using ProfileConstant = std::vector<ProfileConstantCell>;
// The knots delimit the source support. The density is zero elsewhere in the profile domain.
using ProfileLinear = std::array<ProfileKnot, 3>;

// Test fixture with a constant background and a nonnegative local residual that vanishes at its edges.
struct ProfileHybrid {
    ProfileInterval refinedCell;
    double backgroundDensityKilogramsPerCubicMetre;
    ProfileLinear localResidual;
};

inline constexpr ProfileInterval profileDomain{0.0, 1.0};
inline constexpr double profileCrossSectionSquareMetres = 1.0;

// Boundaries strictly increase and partition profileDomain.
ProfileConstant buildConstantProfile(std::span<const double> boundariesMetres, const ProfileLinear& prescribed);

double readProfileDensity(const ProfileConstant& profile, double coordinateMetres);
double readProfileDensity(const ProfileLinear& profile, double coordinateMetres);
double readProfileDensity(const ProfileHybrid& profile, double coordinateMetres);

ProfileRegionReading readProfileRegion(const ProfileConstant& profile, ProfileInterval interval);
ProfileRegionReading readProfileRegion(const ProfileLinear& profile, ProfileInterval interval);
ProfileRegionReading readProfileRegion(const ProfileHybrid& profile, ProfileInterval interval);

} // namespace derivean::engine::test::spatialAccuracy
